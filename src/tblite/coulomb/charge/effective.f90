! This file is part of tblite.
! SPDX-Identifier: LGPL-3.0-or-later
!
! tblite is free software: you can redistribute it and/or modify it under
! the terms of the GNU Lesser General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! tblite is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU Lesser General Public License for more details.
!
! You should have received a copy of the GNU Lesser General Public License
! along with tblite.  If not, see <https://www.gnu.org/licenses/>.

!> @file tblite/coulomb/charge/effective.f90
!> Provides an effective Coulomb operator for isotropic electrostatic interactions

!> Isotropic second-order electrostatics using an effective Coulomb operator
module tblite_coulomb_charge_effective
   use mctc_env, only : wp, error_type, fatal_error
   use mctc_io, only : structure_type
   use mctc_io_math, only : outerprod
   use tblite_coulomb_cache, only : coulomb_cache
   use tblite_coulomb_charge_type, only : coulomb_charge_type
   use tblite_coulomb_ewald, only : ewald_cache, max_ewald_power, get_ewald_sums, &
      & get_ewald_sum_derivs
   use tblite_partition, only : pair_list
   implicit none
   private

   public :: new_effective_coulomb
   public :: average_interface, harmonic_average, arithmetic_average, geometric_average


   !> Kernels without a closed-form residual, only available for finite systems
   integer, parameter :: kernel_none = 0
   !> Mataga-Nishimoto kernel, gexp = 1
   integer, parameter :: kernel_mn = 1
   !> Klopman-Ohno kernel, gexp = 2
   integer, parameter :: kernel_ko = 2

   !> Effective, Klopman-Ohno-type, second-order electrostatics
   type, public, extends(coulomb_charge_type) :: effective_coulomb
      !> Hubbard parameter for each shell and species
      real(wp), allocatable :: hubbard(:, :, :, :)
      !> Exponent of Coulomb kernel
      real(wp) :: gexp
      !> Coefficients of the Ewald-summed inverse powers 1/r^n for each shell pair and species,
      !> with shape (npow, mshell, mshell, nid, nid)
      real(wp), allocatable :: coeff(:, :, :, :, :)
      !> Kernel with a closed-form short-range residual for the periodic lattice sums
      integer :: kernel = kernel_none
   contains
      !> Evaluate the Coulomb matrix blocks of the locally owned atom pairs
      procedure :: get_coulomb_matrix
      !> Evaluate the Coulomb matrix derivatives of one atom pair
      procedure :: get_pair_derivs
   end type effective_coulomb


   abstract interface
      !> Average Hubbard parameter for two shells
      pure function average_interface(gi, gj) result(gij)
         import :: wp
         !> Hubbard parameter of shell i
         real(wp), intent(in) :: gi
         !> Hubbard parameter of shell j
         real(wp), intent(in) :: gj
         !> Averaged Hubbard parameter
         real(wp) :: gij
      end function average_interface
   end interface

   real(wp), parameter :: eps = sqrt(epsilon(0.0_wp))
   real(wp), parameter :: conv = epsilon(0.0_wp)
   !> Real-space cutoff for the short-range residual of the kernel
   real(wp), parameter :: residual_cutoff = 40.0_wp
   !> Binomial coefficients of the Klopman-Ohno expansion in inverse powers of r
   real(wp), parameter :: ko_binomial(0:4) = [1.0_wp, -0.5_wp, 0.375_wp, -0.3125_wp, 0.2734375_wp]
   character(len=*), parameter :: label = "isotropic Klopman-Ohno-Mataga-Nishimoto electrostatics"

contains

!> Construct new effective electrostatic interaction container
subroutine new_effective_coulomb(self, mol, gexp, hubbard, average, nshell, error)
   !> Instance of the electrostatic container
   type(effective_coulomb), intent(out) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Exponent of Coulomb kernel
   real(wp), intent(in) :: gexp
   !> Averaging function for Hubbard parameter of a shell-pair
   procedure(average_interface) :: average
   !> Hubbard parameter for all shells and species
   real(wp), intent(in) :: hubbard(:, :)
   !> Number of shells for each species
   integer, intent(in), optional :: nshell(:)
   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer :: mshell
   integer :: isp, jsp, ish, jsh, ind, iat, n, npow
   real(wp) :: gam, weight(max_ewald_power)

   self%label = label

   self%shell_resolved = present(nshell)
   if (present(nshell)) then
      mshell = maxval(nshell)
      self%nshell = nshell(mol%id)
   else
      mshell = 1
      self%nshell = spread(1, 1, mol%nat)
   end if
   allocate(self%offset(mol%nat))
   ind = 0
   do iat = 1, mol%nat
      self%offset(iat) = ind
      ind = ind + self%nshell(iat)
   end do

   self%gexp = gexp

   if (present(nshell)) then
      allocate(self%hubbard(mshell, mshell, mol%nid, mol%nid))
      do isp = 1, mol%nid
         do jsp = 1, mol%nid
            self%hubbard(:, :, jsp, isp) = 0.0_wp
            do ish = 1, nshell(isp)
               do jsh = 1, nshell(jsp)
                  self%hubbard(jsh, ish, jsp, isp) = &
                     & average(hubbard(ish, isp), hubbard(jsh, jsp))
               end do
            end do
         end do
      end do
   else
      allocate(self%hubbard(1, 1, mol%nid, mol%nid))
      do isp = 1, mol%nid
         do jsp = 1, mol%nid
            self%hubbard(1, 1, jsp, isp) = average(hubbard(1, isp), hubbard(1, jsp))
         end do
      end do
   end if

   ! Expansion coefficients c_n = w_n a^(n-1) of the kernel in 1/r^n, a = 1/gam,
   ! only available for the Klopman-Ohno and the Mataga-Nishimoto kernel,
   ! which restricts the periodic lattice sums to these two kernels
   weight(:) = 0.0_wp
   if (abs(gexp - 2.0_wp) < eps) then
      npow = 2*ubound(ko_binomial, 1) + 1
      weight(1:npow:2) = ko_binomial
      self%kernel = kernel_ko
   else if (abs(gexp - 1.0_wp) < eps) then
      npow = max_ewald_power
      weight(:npow) = [((-1.0_wp)**(n-1), n = 1, npow)]
      self%kernel = kernel_mn
   else
      if (any(mol%periodic)) then
         call fatal_error(error, "Periodic effective Coulomb kernel requires gexp = 1 or gexp = 2")
         return
      end if
      npow = 0
   end if

   allocate(self%coeff(npow, size(self%hubbard, 1), size(self%hubbard, 2), mol%nid, mol%nid), &
      & source=0.0_wp)
   do isp = 1, mol%nid
      do jsp = 1, mol%nid
         do ish = 1, size(self%hubbard, 2)
            do jsh = 1, size(self%hubbard, 1)
               gam = self%hubbard(jsh, ish, jsp, isp)
               if (gam <= 0.0_wp) cycle
               self%coeff(:, jsh, ish, jsp, isp) = weight(:npow)*[(gam**(1-n), n = 1, npow)]
            end do
         end do
      end do
   end do

end subroutine new_effective_coulomb


!> Harmonic averaging functions for hardnesses in GFN1-xTB
pure function harmonic_average(gi, gj) result(gij)
   !> Hubbard parameter of shell i
   real(wp), intent(in) :: gi
   !> Hubbard parameter of shell j
   real(wp), intent(in) :: gj
   !> Averaged Hubbard parameter
   real(wp) :: gij

   gij = 2.0_wp/(1.0_wp/gi+1.0_wp/gj)

end function harmonic_average


!> Arithmetic averaging functions for hardnesses in GFN2-xTB
pure function arithmetic_average(gi, gj) result(gij)
   !> Hubbard parameter of shell i
   real(wp), intent(in) :: gi
   !> Hubbard parameter of shell j
   real(wp), intent(in) :: gj
   !> Averaged Hubbard parameter
   real(wp) :: gij

   gij = 0.5_wp*(gi+gj)

end function arithmetic_average


!> Geometric averaging functions for hardnesses
pure function geometric_average(gi, gj) result(gij)
   !> Hubbard parameter of shell i
   real(wp), intent(in) :: gi
   !> Hubbard parameter of shell j
   real(wp), intent(in) :: gj
   !> Averaged Hubbard parameter
   real(wp) :: gij

   gij = sqrt(gi*gj)

end function geometric_average


!> Evaluate the Coulomb matrix blocks of the locally owned atom pairs
subroutine get_coulomb_matrix(self, mol, cache)
   !> Instance of the electrostatic container
   class(effective_coulomb), intent(in) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Reusable data container, local pair list and Coulomb blocks to overwrite
   type(coulomb_cache), intent(inout) :: cache

   cache%local_amat(:, :, :) = 0.0_wp
   if (any(mol%periodic)) then
      call cache%charge_ewald%update(mol%lattice, cache%alpha, conv, size(self%coeff, 1), &
         & residual_cutoff)
      call get_amat_3d(mol, self%nshell, self%hubbard, self%coeff, self%kernel, &
         & cache%alpha, cache%charge_ewald, cache%local_amat, cache%pairs)
   else
      call get_amat_0d(mol, self%nshell, self%hubbard, self%gexp, cache%local_amat, cache%pairs)
   end if
end subroutine get_coulomb_matrix


!> Evaluate Coulomb matrix for finite systems
subroutine get_amat_0d(mol, nshell, hubbard, gexp, amat, pairs)
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Number of shells for each atom
   integer, intent(in) :: nshell(:)
   !> Hubbard parameter parameter for each shell
   real(wp), intent(in) :: hubbard(:, :, :, :)
   !> Exponent of Coulomb kernel
   real(wp), intent(in) :: gexp
   !> Coulomb blocks in local pair order
   real(wp), intent(inout) :: amat(:, :, :)
   !> Locally owned atom pairs in row order
   type(pair_list), intent(in) :: pairs

   integer :: iat, jat, izp, jzp, ipair, jpair, ish, jsh
   real(wp) :: vec(3), r1, r1g, gam, tmp

   ! Cyclic rows balance the triangular pair loop without changing MPI ownership.
   !$omp parallel do default(none) schedule(dynamic) &
   !$omp shared(amat, mol, nshell, hubbard, gexp, pairs) &
   !$omp private(iat, izp, ipair, ish, jat, jzp, jpair, jsh, gam, vec, r1, r1g, tmp)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      do ipair = pairs%offset(iat-1)+1, pairs%offset(iat)
         jat = pairs%neighbour(ipair)
         if (jat > iat) cycle
         jpair = pairs%find(jat, iat)
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r1 = norm2(vec)
         r1g = r1**gexp
         do ish = 1, nshell(iat)
            do jsh = 1, merge(ish, nshell(jat), iat == jat)
               gam = hubbard(jsh, ish, jzp, izp)
               tmp = gam
               if (iat /= jat) tmp = 1.0_wp/(r1g + gam**(-gexp))**(1.0_wp/gexp)
               if (iat /= jat .or. ish /= jsh) amat(jsh, ish, jpair) = amat(jsh, ish, jpair) + tmp
               amat(ish, jsh, ipair) = amat(ish, jsh, ipair) + tmp
            end do
         end do
      end do
   end do

end subroutine get_amat_0d


!> Evaluate the coulomb matrix for 3D systems
subroutine get_amat_3d(mol, nshell, hubbard, coeff, kernel, alpha, ewald, amat, pairs)
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Number of shells per atom
   integer, intent(in) :: nshell(:)
   !> Hubbard parameter for each shell pair and species
   real(wp), intent(in) :: hubbard(:, :, :, :)
   !> Coefficients of the Ewald-summed inverse powers for each shell pair and species
   real(wp), intent(in) :: coeff(:, :, :, :, :)
   !> Kernel providing the short-range residual beyond the Ewald-summed inverse powers
   integer, intent(in) :: kernel
   !> Convergence factor for Ewald sum
   real(wp), intent(in) :: alpha
   !> Cached Ewald lattice data
   type(ewald_cache), intent(in) :: ewald
   !> Coulomb blocks in local pair order
   real(wp), intent(inout) :: amat(:, :, :)
   !> Locally owned atom pairs in row order
   type(pair_list), intent(in) :: pairs

   integer :: iat, jat, izp, jzp, ipair, jpair, ish, jsh, npow, itr
   real(wp) :: vec(3), rij(3), r2, invr, gam, rho, aval
   real(wp) :: sums(max_ewald_power), sr(maxval(nshell), maxval(nshell))

   npow = size(coeff, 1)

   !$omp parallel do default(none) schedule(dynamic) shared(amat) &
   !$omp shared(mol, nshell, hubbard, coeff, kernel, npow, alpha, ewald, pairs) &
   !$omp private(iat, izp, ipair, ish, jat, jzp, jpair, jsh, itr, gam, vec, rij) &
   !$omp private(r2, invr, rho, aval, sums, sr)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      do ipair = pairs%offset(iat-1)+1, pairs%offset(iat)
         jat = pairs%neighbour(ipair)
         if (jat > iat) cycle
         jpair = pairs%find(jat, iat)
         jzp = mol%id(jat)
         vec = mol%xyz(:, iat) - mol%xyz(:, jat)
         ! All shell pairs share the short-range images of the residual
         sr = 0.0_wp
         do itr = 1, size(ewald%strans, 2)
            rij = vec + ewald%strans(:, itr)
            r2 = dot_product(rij, rij)
            if (r2 < eps*eps) cycle
            invr = 1.0_wp/sqrt(r2)
            do ish = 1, nshell(iat)
               do jsh = 1, merge(ish, nshell(jat), iat == jat)
                  gam = hubbard(jsh, ish, jzp, izp)
                  select case(kernel)
                  case(kernel_ko)
                     call get_residual_ko(1.0_wp/gam, r2, invr, rho)
                  case(kernel_mn)
                     call get_residual_mn(1.0_wp/gam, r2, invr, rho)
                  case default
                     rho = 0.0_wp
                  end select
                  sr(jsh, ish) = sr(jsh, ish) + rho
               end do
            end do
         end do
         call get_ewald_sums(vec, alpha, ewald, iat == jat, npow, sums)
         do ish = 1, nshell(iat)
            do jsh = 1, merge(ish, nshell(jat), iat == jat)
               gam = hubbard(jsh, ish, jzp, izp)
               aval = dot_product(coeff(:, jsh, ish, jzp, izp), sums(:npow)) &
                  & + sr(jsh, ish)
               if (iat == jat) aval = aval + gam
               if (iat /= jat .or. ish /= jsh) amat(jsh, ish, jpair) = amat(jsh, ish, jpair) + aval
               amat(ish, jsh, ipair) = amat(ish, jsh, ipair) + aval
            end do
         end do
      end do
   end do
end subroutine get_amat_3d


!> Klopman-Ohno residual (r^2 + a^2)^(-1/2) - sum_k b_k a^(2k) / r^(2k+1) of one image
pure subroutine get_residual_ko(a, r2, invr, rho, drho)
   !> Inverse averaged Hubbard parameter
   real(wp), intent(in) :: a
   !> Squared distance of the image
   real(wp), intent(in) :: r2
   !> Inverse distance of the image
   real(wp), intent(in) :: invr
   !> Residual
   real(wp), intent(out) :: rho
   !> Radial derivative of the residual divided by the distance
   real(wp), intent(out), optional :: drho

   integer :: k
   real(wp) :: t, ra, p, dp

   t = a*a*invr*invr
   ra = 1.0_wp/sqrt(r2 + a*a)
   p = ko_binomial(ubound(ko_binomial, 1))
   dp = (2*ubound(ko_binomial, 1)+1)*p
   do k = ubound(ko_binomial, 1)-1, 0, -1
      p = ko_binomial(k) + t*p
      dp = (2*k+1)*ko_binomial(k) + t*dp
   end do
   rho = ra - invr*p
   if (present(drho)) drho = -ra**3 + invr**3*dp
end subroutine get_residual_ko


!> Mataga-Nishimoto residual (a/r)^n / (r + a) beyond the n Ewald-summed inverse powers
!> of one image
pure subroutine get_residual_mn(a, r2, invr, rho, drho)
   !> Inverse averaged Hubbard parameter
   real(wp), intent(in) :: a
   !> Squared distance of the image
   real(wp), intent(in) :: r2
   !> Inverse distance of the image
   real(wp), intent(in) :: invr
   !> Residual
   real(wp), intent(out) :: rho
   !> Radial derivative of the residual divided by the distance
   real(wp), intent(out), optional :: drho

   real(wp) :: ra

   ra = 1.0_wp/(r2*invr + a)
   rho = (a*invr)**max_ewald_power*ra
   if (present(drho)) drho = -rho*(max_ewald_power*invr + ra)*invr
end subroutine get_residual_mn


!> Evaluate the Coulomb matrix derivatives of one atom pair. For iat == jat only the
!> strain derivatives of the shell pairs jsh <= ish are used, otherwise all shell pairs.
subroutine get_pair_derivs(self, mol, cache, iat, jat, dG, dS)
   !> Instance of the electrostatic container
   class(effective_coulomb), intent(in) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Reusable data container, updated for this geometry
   type(coulomb_cache), intent(in) :: cache
   !> First atom
   integer, intent(in) :: iat
   !> Second atom
   integer, intent(in) :: jat
   !> Derivatives with respect to the position of the first atom, indexed by (:, jsh, ish)
   real(wp), intent(out) :: dG(:, :, :)
   !> Strain derivatives, indexed by (:, :, jsh, ish)
   real(wp), intent(out) :: dS(:, :, :, :)

   if (any(mol%periodic)) then
      call get_damat_pair_3d(mol, self%nshell, self%hubbard, self%coeff, self%kernel, &
         & cache%alpha, cache%charge_ewald, iat, jat, dG, dS)
   else
      call get_damat_pair_0d(mol, self%nshell, self%hubbard, self%gexp, iat, jat, dG, dS)
   end if
end subroutine get_pair_derivs


!> Coulomb matrix derivatives of one atom pair in a finite system
subroutine get_damat_pair_0d(mol, nshell, hubbard, gexp, iat, jat, dG, dS)
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Number of shells for each atom
   integer, intent(in) :: nshell(:)
   !> Hubbard parameter for each shell and species
   real(wp), intent(in) :: hubbard(:, :, :, :)
   !> Exponent of Coulomb kernel
   real(wp), intent(in) :: gexp
   !> First atom
   integer, intent(in) :: iat
   !> Second atom
   integer, intent(in) :: jat
   !> Derivatives with respect to the position of the first atom
   real(wp), intent(out) :: dG(:, :, :)
   !> Strain derivatives
   real(wp), intent(out) :: dS(:, :, :, :)

   integer :: izp, jzp, ish, jsh, ic
   real(wp) :: vec(3), r1, r1g, rfac, gam, dtmp

   ! Without a lattice the on-site interaction does not depend on the geometry
   if (iat == jat) then
      dG = 0.0_wp
      dS = 0.0_wp
      return
   end if

   izp = mol%id(iat)
   jzp = mol%id(jat)
   vec = mol%xyz(:, iat) - mol%xyz(:, jat)
   r1 = norm2(vec)
   r1g = r1**gexp
   rfac = -r1**(gexp-2.0_wp)
   do ish = 1, nshell(iat)
      do jsh = 1, nshell(jat)
         gam = hubbard(jsh, ish, jzp, izp)
         dtmp = 1.0_wp/(r1g + gam**(-gexp))
         dtmp = rfac*dtmp*dtmp**(1.0_wp/gexp)
         dG(:, jsh, ish) = dtmp*vec
         do ic = 1, 3
            dS(:, ic, jsh, ish) = dG(:, jsh, ish)*vec(ic)
         end do
      end do
   end do
end subroutine get_damat_pair_0d


!> Coulomb matrix derivatives of one atom pair in a 3D system from the generalized
!> Ewald sums of the inverse powers and the real-space sum of the residual
subroutine get_damat_pair_3d(mol, nshell, hubbard, coeff, kernel, alpha, ewald, &
      & iat, jat, dG, dS)
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Number of shells for each atom
   integer, intent(in) :: nshell(:)
   !> Hubbard parameter for each shell and species
   real(wp), intent(in) :: hubbard(:, :, :, :)
   !> Coefficients of the Ewald-summed inverse powers for each shell pair and species
   real(wp), intent(in) :: coeff(:, :, :, :, :)
   !> Kernel providing the short-range residual beyond the Ewald-summed inverse powers
   integer, intent(in) :: kernel
   !> Ewald splitting parameter
   real(wp), intent(in) :: alpha
   !> Cached Ewald lattice data
   type(ewald_cache), intent(in) :: ewald
   !> First atom
   integer, intent(in) :: iat
   !> Second atom
   integer, intent(in) :: jat
   !> Derivatives with respect to the position of the first atom
   real(wp), intent(out) :: dG(:, :, :)
   !> Strain derivatives
   real(wp), intent(out) :: dS(:, :, :, :)

   integer :: izp, jzp, ish, jsh, n, itr, npow
   real(wp) :: vec(3), rij(3), vv(3, 3), r2, invr, gam, rho, drho
   real(wp) :: dgn(3, max_ewald_power), dsn(3, 3, max_ewald_power)

   izp = mol%id(iat)
   jzp = mol%id(jat)
   vec = mol%xyz(:, iat) - mol%xyz(:, jat)
   npow = size(coeff, 1)
   dG = 0.0_wp
   dS = 0.0_wp
   ! All shell pairs share the short-range images of the residual
   do itr = 1, size(ewald%strans, 2)
      rij = vec + ewald%strans(:, itr)
      r2 = dot_product(rij, rij)
      if (r2 < eps*eps) cycle
      invr = 1.0_wp/sqrt(r2)
      vv = outerprod(rij, rij)
      do ish = 1, nshell(iat)
         do jsh = 1, merge(ish, nshell(jat), iat == jat)
            gam = hubbard(jsh, ish, jzp, izp)
            select case(kernel)
            case(kernel_ko)
               call get_residual_ko(1.0_wp/gam, r2, invr, rho, drho)
            case(kernel_mn)
               call get_residual_mn(1.0_wp/gam, r2, invr, rho, drho)
            case default
               rho = 0.0_wp
               drho = 0.0_wp
            end select
            dG(:, jsh, ish) = dG(:, jsh, ish) + drho*rij
            dS(:, :, jsh, ish) = dS(:, :, jsh, ish) + drho*vv
         end do
      end do
   end do

   call get_ewald_sum_derivs(vec, alpha, ewald, npow, dgn, dsn)
   do ish = 1, nshell(iat)
      do jsh = 1, merge(ish, nshell(jat), iat == jat)
         do n = 1, npow
            dG(:, jsh, ish) = dG(:, jsh, ish) + coeff(n, jsh, ish, jzp, izp)*dgn(:, n)
            dS(:, :, jsh, ish) = dS(:, :, jsh, ish) + coeff(n, jsh, ish, jzp, izp)*dsn(:, :, n)
         end do
      end do
   end do
end subroutine get_damat_pair_3d


end module tblite_coulomb_charge_effective
