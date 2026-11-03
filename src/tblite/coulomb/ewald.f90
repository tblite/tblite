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

!> @file tblite/coulomb/ewald.f90
!> Provides an utilities for implementing Ewald summations

!> Helper tools for dealing with Ewald summation related calculations
module tblite_coulomb_ewald
   use mctc_env, only : wp
   use mctc_io_constants, only : pi
   use mctc_io_math, only : matdet_3x3, matinv_3x3, outerprod
   use tblite_cutoff, only : get_lattice_points
   implicit none
   private

   public :: get_alpha, get_dir_cutoff, get_rec_cutoff, ewald_cache
   public :: max_ewald_power, get_ewald_sums, get_ewald_sum_derivs

   real(wp), parameter :: twopi = 2 * pi
   real(wp), parameter :: sqrtpi = sqrt(pi)
   real(wp), parameter :: eps = sqrt(epsilon(0.0_wp))

   !> Highest inverse power of the distance with a generalized Ewald sum
   integer, parameter :: max_ewald_power = 10
   !> Gamma function at half-integer arguments, Γ(n/2) for n = 1, ..., max_ewald_power
   real(wp), parameter :: gamma_half(max_ewald_power) = [sqrtpi, 1.0_wp, 0.5_wp*sqrtpi, &
      & 1.0_wp, 0.75_wp*sqrtpi, 2.0_wp, 1.875_wp*sqrtpi, 6.0_wp, 6.5625_wp*sqrtpi, 24.0_wp]

   !> Euler-Mascheroni constant
   real(wp), parameter :: euler_gamma = 0.57721566490153286061_wp
   !> Constant of the k = 0 term of the generalized Ewald sum for 1/r^3
   real(wp), parameter :: s3_constant = 0.5_wp*(log(pi) - 2.0_wp + euler_gamma &
      & + 2.0_wp*log(2.0_wp))

   !> Cell-dependent lattice sums data, shared by energies and derivatives.
   !> These do not depend on coordinates or on the work partition.
   type :: ewald_cache
      !> Lattice vectors used to build the coefficients
      real(wp), private :: lattice(3, 3)
      !> Ewald splitting parameter used to build the coefficients
      real(wp), private :: alpha
      !> Convergence tolerance used to select reciprocal vectors
      real(wp), private :: tolerance
      !> Highest inverse power of the distance with reciprocal coefficients
      integer, private :: max_power = 1
      !> Real-space cutoff of the short-range translations, zero if not requested
      real(wp), private :: short_cutoff = 0.0_wp
      !> Unit cell volume
      real(wp) :: vol
      !> Real-space lattice translations within the direct-space Ewald cutoff
      real(wp), allocatable :: dtrans(:, :)
      !> Lattice translations within the short-range cutoff, allocated only if requested
      real(wp), allocatable :: strans(:, :)
      !> Nonzero reciprocal vectors, with shape (3, nvec)
      real(wp), allocatable :: vec(:, :)
      !> Reciprocal 1/r coefficients, excluding the pair phase
      real(wp), allocatable :: weight(:)
      !> Strain derivatives of weight at fixed alpha, with shape (3, 3, nvec)
      real(wp), allocatable :: strain(:, :, :)
      !> Reciprocal 1/r^n coefficients with shape (nvec, 2:max_power), allocated for max_power > 1
      real(wp), allocatable :: weight_power(:, :)
      !> Strain derivatives of weight_power at fixed alpha, with shape (3, 3, nvec, 2:max_power)
      real(wp), allocatable :: strain_power(:, :, :, :)
   contains
      !> Reuse or rebuild coefficients for the supplied cell and kernel
      procedure :: update => update_ewald_cache
   end type ewald_cache



   !> Evaluator for interaction term
   type, abstract :: term_type
   contains
      !> Interaction at specified distance
      procedure(get_value), deferred :: get_value
   end type term_type

   abstract interface
      !> Interaction at specified distance
      pure function get_value(self, dist, alpha, vol) result(val)
         import :: term_type, wp
         !> Instance of interaction
         class(term_type), intent(in) :: self
         !> Distance between the two atoms
         real(wp), intent(in) :: dist
         !> Parameter of the Ewald summation
         real(wp), intent(in) :: alpha
         !> Volume of the real space unit cell
         real(wp), intent(in) :: vol
         !> Value of the interaction
         real(wp) :: val
      end function get_value
   end interface

   !> Real space Coulombic interaction 1/R
   type, extends(term_type) :: dir_term
   contains
      procedure :: get_value => dir_value
   end type dir_term

   !> Reciprocal space Coulombic interaction 1/R in 3D
   type, extends(term_type) :: rec_3d_term
   contains
      procedure :: get_value => rec_3d_value
   end type rec_3d_term

   !> Real space Coulombic interaction 1/R^2
   type, extends(term_type) :: dir_mp_term
   contains
      procedure :: get_value => dir_mp_value
   end type dir_mp_term

   !> Reciprocal space Coulombic interaction 1/R^2 in 3D
   type, extends(term_type) :: rec_3d_mp_term
   contains
      procedure :: get_value => rec_3d_mp_value
   end type rec_3d_mp_term

contains


!> Rebuild only when the cell, splitting parameter, tolerance, highest power or
!> short-range cutoff changes.
subroutine update_ewald_cache(self, lattice, alpha, tolerance, max_power, short_cutoff)
   !> Cached reciprocal-space coefficients
   class(ewald_cache), intent(inout) :: self
   !> Real-space lattice vectors
   real(wp), intent(in) :: lattice(3, 3)
   !> Ewald splitting parameter
   real(wp), intent(in) :: alpha
   !> Convergence tolerance for selecting reciprocal vectors
   real(wp), intent(in) :: tolerance
   !> Highest inverse power of the distance; absent selects only 1/r
   integer, intent(in), optional :: max_power
   !> Real-space cutoff of the short-range translations; absent builds none
   real(wp), intent(in), optional :: short_cutoff

   integer :: itr, b, n, nvec, npow
   real(wp) :: scut, rec_lat(3, 3), g2, g1, x, fac, weight, scale, ex, s
   real(wp) :: upper(max_ewald_power), gg(3, 3)
   real(wp), allocatable :: trans(:, :)

   npow = 1
   if (present(max_power)) npow = max_power
   scut = 0.0_wp
   if (present(short_cutoff)) scut = short_cutoff
   if (allocated(self%vec)) then
      if (all(self%lattice == lattice) .and. self%alpha == alpha &
         & .and. self%tolerance == tolerance .and. self%max_power == npow &
         & .and. self%short_cutoff == scut) return
      deallocate(self%vec, self%weight, self%strain, self%dtrans)
      if (allocated(self%weight_power)) deallocate(self%weight_power, self%strain_power)
      if (allocated(self%strans)) deallocate(self%strans)
   end if
   self%lattice = lattice
   self%alpha = alpha
   self%tolerance = tolerance
   self%max_power = npow
   self%short_cutoff = scut
   self%vol = abs(matdet_3x3(lattice))
   call get_lattice_points([.true.], lattice, get_dir_cutoff(alpha, tolerance), self%dtrans)
   if (scut > 0.0_wp) call get_lattice_points([.true.], lattice, scut, self%strans)
   rec_lat = twopi*transpose(matinv_3x3(lattice))
   call get_lattice_points([.true.], rec_lat, get_rec_cutoff(alpha, self%vol, tolerance), trans)
   nvec = size(trans, 2) - 1
   allocate(self%vec(3, nvec), self%weight(nvec), self%strain(3, 3, nvec), source=0.0_wp)
   self%vec(:, :) = trans(:, 2:)
   if (npow > 1) allocate(self%weight_power(nvec, 2:npow), &
      & self%strain_power(3, 3, nvec, 2:npow), source=0.0_wp)
   fac = 4*pi/self%vol
   do itr = 1, nvec
      g2 = dot_product(self%vec(:, itr), self%vec(:, itr))
      if (g2 <= 0.0_wp) cycle
      x = g2/(4*alpha*alpha)
      ! Preserve the small-G exclusion of the Coulomb 1/r kernels.
      if (g2 >= eps) then
         weight = fac*exp(-x)/g2
         scale = 2/g2 + 0.5_wp/(alpha*alpha)
         self%weight(itr) = weight
         self%strain(:, :, itr) = weight*scale*outerprod(self%vec(:, itr), self%vec(:, itr))
         do b = 1, 3
            self%strain(b, b, itr) = self%strain(b, b, itr) - weight
         end do
      end if
      if (npow < 2) cycle
      ! Upper incomplete gamma functions Γ((3-n)/2, x) by downward recurrence
      ex = exp(-x)
      upper(2) = sqrtpi*erfc(sqrt(x))
      upper(3) = expint_e1(x)
      do n = 4, npow
         s = 0.5_wp*real(3 - n, wp)
         upper(n) = (upper(n-2) - x**s*ex)/s
      end do
      g1 = sqrt(g2)
      gg = outerprod(self%vec(:, itr), self%vec(:, itr))/g2
      do n = 2, npow
         weight = pi*sqrtpi/(self%vol*gamma_half(n))*(0.5_wp*g1)**(n-3)*upper(n)
         self%weight_power(itr, n) = weight
         self%strain_power(:, :, itr, n) = (2*pi*sqrtpi*alpha**(n-3)*ex/(self%vol*gamma_half(n)) &
            & - real(n-3, wp)*weight)*gg
         do b = 1, 3
            self%strain_power(b, b, itr, n) = self%strain_power(b, b, itr, n) - weight
         end do
      end do
   end do
end subroutine update_ewald_cache

!> Real-space terms Q(n/2, alpha^2 r^2)/r^n of the generalized Ewald sums and
!> the scaled Gaussians alpha^n exp(-alpha^2 r^2)/Γ(n/2) entering their derivatives
pure subroutine get_real_terms(r1, alpha, npow, fn, en)
   !> Distance
   real(wp), intent(in) :: r1
   !> Ewald splitting parameter
   real(wp), intent(in) :: alpha
   !> Highest inverse power of the distance
   integer, intent(in) :: npow
   !> Real-space terms for n = 1, ..., npow
   real(wp), intent(out) :: fn(:)
   !> Scaled Gaussians for n = 1, ..., npow
   real(wp), intent(out) :: en(:)

   integer :: n
   real(wp) :: ar, ex, qn(max_ewald_power)

   ar = alpha*r1
   ex = exp(-ar*ar)
   do n = 1, npow
      select case(n)
      case(1)
         qn(n) = erfc(ar)
      case(2)
         qn(n) = ex
      case default
         qn(n) = qn(n-2) + ar**(n-2)*ex/gamma_half(n)
      end select
      fn(n) = qn(n)/r1**n
      en(n) = alpha**n*ex/gamma_half(n)
   end do
end subroutine get_real_terms

!> Generalized Ewald sums S_n, n = 1..npow, of one pair including k=0 and self terms
subroutine get_ewald_sums(rij, alpha, ewald, onsite, npow, sums)
   !> Displacement between the atom pair
   real(wp), intent(in) :: rij(3)
   !> Ewald splitting parameter
   real(wp), intent(in) :: alpha
   !> Cached lattice sums data, built for at least npow powers
   type(ewald_cache), intent(in) :: ewald
   !> Whether both indices belong to the same atom
   logical, intent(in) :: onsite
   !> Highest inverse power of the distance
   integer, intent(in) :: npow
   !> Generalized Ewald sums for n = 1, ..., npow
   real(wp), intent(out) :: sums(:)

   integer :: itr, n
   real(wp) :: vec(3), r1, cosk, fn(max_ewald_power), en(max_ewald_power)

   sums(:npow) = 0.0_wp
   do itr = 1, size(ewald%dtrans, 2)
      vec = rij + ewald%dtrans(:, itr)
      r1 = norm2(vec)
      if (r1 < eps) cycle
      call get_real_terms(r1, alpha, npow, fn, en)
      sums(:npow) = sums(:npow) + fn(:npow)
   end do

   do itr = 1, size(ewald%weight)
      cosk = cos(dot_product(rij, ewald%vec(:, itr)))
      sums(1) = sums(1) + ewald%weight(itr)*cosk
      do n = 2, npow
         sums(n) = sums(n) + ewald%weight_power(itr, n)*cosk
      end do
   end do

   do n = 1, npow
      sums(n) = sums(n) + get_ewald_k0(n, alpha, ewald%vol)
      if (onsite) sums(n) = sums(n) - 2*alpha**n/(n*gamma_half(n))
   end do
end subroutine get_ewald_sums

!> Cartesian and strain derivatives of S_n at fixed alpha
subroutine get_ewald_sum_derivs(rij, alpha, ewald, npow, dg, ds)
   !> Displacement between the atom pair
   real(wp), intent(in) :: rij(3)
   !> Ewald splitting parameter
   real(wp), intent(in) :: alpha
   !> Cached lattice sums data, built for at least npow powers
   type(ewald_cache), intent(in) :: ewald
   !> Highest inverse power of the distance
   integer, intent(in) :: npow
   !> Derivatives with respect to the displacement, with shape (3, npow)
   real(wp), intent(out) :: dg(:, :)
   !> Derivatives with respect to strain deformations, with shape (3, 3, npow)
   real(wp), intent(out) :: ds(:, :, :)

   integer :: itr, n, b
   real(wp) :: vec(3), vv(3, 3), r1, r2, dtmp, phase, cosk, sink, k0
   real(wp) :: fn(max_ewald_power), en(max_ewald_power)

   dg(:, :npow) = 0.0_wp
   ds(:, :, :npow) = 0.0_wp
   do itr = 1, size(ewald%dtrans, 2)
      vec = rij + ewald%dtrans(:, itr)
      r1 = norm2(vec)
      if (r1 < eps) cycle
      r2 = r1*r1
      vv = outerprod(vec, vec)
      call get_real_terms(r1, alpha, npow, fn, en)
      do n = 1, npow
         dtmp = -(n*fn(n) + 2*en(n))/r2
         dg(:, n) = dg(:, n) + dtmp*vec
         ds(:, :, n) = ds(:, :, n) + dtmp*vv
      end do
   end do

   do itr = 1, size(ewald%weight)
      vec = ewald%vec(:, itr)
      phase = dot_product(rij, vec)
      cosk = cos(phase)
      sink = sin(phase)
      dg(:, 1) = dg(:, 1) - ewald%weight(itr)*sink*vec
      ds(:, :, 1) = ds(:, :, 1) + cosk*ewald%strain(:, :, itr)
      do n = 2, npow
         dg(:, n) = dg(:, n) - ewald%weight_power(itr, n)*sink*vec
         ds(:, :, n) = ds(:, :, n) + cosk*ewald%strain_power(:, :, itr, n)
      end do
   end do

   do n = 1, npow
      k0 = get_ewald_k0(n, alpha, ewald%vol)
      do b = 1, 3
         ds(b, b, n) = ds(b, b, n) - k0
      end do
   end do
end subroutine get_ewald_sum_derivs

!> Reciprocal k = 0 term of the generalized Ewald sum for 1/r^n.
!> For n = 1 this is the neutralizing background -pi/(V alpha^2).
pure function get_ewald_k0(n, alpha, vol) result(k0)
   !> Inverse power of the distance
   integer, intent(in) :: n
   !> Ewald splitting parameter
   real(wp), intent(in) :: alpha
   !> Unit cell volume
   real(wp), intent(in) :: vol
   !> Constant contribution to the lattice sum
   real(wp) :: k0

   if (n == 3) then
      k0 = 4*pi/vol*(log(alpha/sqrtpi) + s3_constant)
   else
      k0 = 2*pi*sqrtpi*alpha**(n-3)/(vol*gamma_half(n)*real(n-3, wp))
   end if
end function get_ewald_k0

!> Exponential integral E1(x) for positive x
pure function expint_e1(x) result(e1)
   !> Positive argument of the exponential integral
   real(wp), intent(in) :: x
   !> Exponential integral E1(x)
   real(wp) :: e1

   integer :: iter
   real(wp) :: term, sum, a, b, c, d, delta, h
   real(wp), parameter :: fpmin = 10.0_wp*tiny(1.0_wp)

   if (x <= 1.0_wp) then
      term = 1.0_wp
      sum = 0.0_wp
      do iter = 1, 100
         term = -term*x/real(iter, wp)
         sum = sum + term/real(iter, wp)
         if (abs(term) < epsilon(1.0_wp)*abs(sum)) exit
      end do
      e1 = -euler_gamma - log(x) - sum
   else
      b = x + 1.0_wp
      c = 1.0_wp/fpmin
      d = 1.0_wp/b
      h = d
      do iter = 1, 100
         a = -real(iter*iter, wp)
         b = b + 2.0_wp
         d = 1.0_wp/max(abs(a*d + b), fpmin)*sign(1.0_wp, a*d + b)
         c = b + a/c
         if (abs(c) < fpmin) c = fpmin
         delta = c*d
         h = h*delta
         if (abs(delta - 1.0_wp) < epsilon(1.0_wp)) exit
      end do
      e1 = exp(-x)*h
   end if
end function expint_e1


!> Convenience interface to determine Ewald splitting parameter
subroutine get_alpha(lattice, alpha, multipole)
   !> Lattice vectors
   real(wp), intent(in) :: lattice(:, :)
   !> Estimated Ewald splitting parameter
   real(wp), intent(out) :: alpha
   !> Multipole expansion is used
   logical, intent(in) :: multipole

   real(wp) :: vol, rec_lat(3, 3)
   class(term_type), allocatable :: dirv, recv

   vol = abs(matdet_3x3(lattice))
   rec_lat = twopi*transpose(matinv_3x3(lattice))
   if (multipole) then
      dirv = dir_mp_term()
      recv = rec_3d_mp_term()
   else
      dirv = dir_term()
      recv = rec_3d_term()
   end if

   call search_alpha(lattice, rec_lat, vol, eps, dirv, recv, alpha)
end subroutine get_alpha


!> Get optimal alpha-parameter for the Ewald summation by finding alpha, where
!> decline of real and reciprocal part of Ewald are equal.
subroutine search_alpha(lattice, rec_lat, volume, tolerance, dirv, recv, alpha)
   !> Lattice vectors
   real(wp), intent(in) :: lattice(:,:)
   !> Reciprocal vectors
   real(wp), intent(in) :: rec_lat(:,:)
   !> Volume of the unit cell
   real(wp), intent(in) :: volume
   !> Tolerance for difference in real and rec. part
   real(wp), intent(in) :: tolerance
   !> Real-space interaction term
   class(term_type), intent(in) :: dirv
   !> Reciprocal space interaction term
   class(term_type), intent(in) :: recv
   !> Optimal alpha
   real(wp), intent(out) :: alpha

   real(wp) :: alpl, alpr, rlen, dlen, diff
   real(wp), parameter :: alpha0 = sqrt(epsilon(0.0_wp))
   integer, parameter :: niter = 30
   integer :: ibs, stat

   rlen = sqrt(minval(sum(rec_lat(:,:)**2, dim=1)))
   dlen = sqrt(minval(sum(lattice(:,:)**2, dim=1)))

   stat = 0
   alpha = alpha0
   diff = rec_dir_diff(alpha, dirv, recv, rlen, dlen, volume)
   do while (diff < -tolerance .and. alpha <= huge(1.0_wp))
      alpha = 2.0_wp * alpha
      diff = rec_dir_diff(alpha, dirv, recv, rlen, dlen, volume)
   end do
   if (alpha > huge(1.0_wp)) then
      stat = 1
   else if (alpha == alpha0) then
      stat = 2
   end if

   if (stat == 0) then
      alpl = 0.5_wp * alpha
      do while (diff < tolerance .and. alpha <= huge(1.0_wp))
         alpha = 2.0_wp * alpha
         diff = rec_dir_diff(alpha, dirv, recv, rlen, dlen, volume)
      end do
      if (alpha > huge(1.0_wp)) then
         stat = 3
      end if
   end if

   if (stat == 0) then
      alpr = alpha
      alpha = (alpl + alpr) * 0.5_wp
      ibs = 0
      diff = rec_dir_diff(alpha, dirv, recv, rlen, dlen, volume)
      do while (abs(diff) > tolerance .and. ibs <= niter)
         if (diff < 0) then
            alpl = alpha
         else
            alpr = alpha
         end if
         alpha = (alpl + alpr) * 0.5_wp
         diff = rec_dir_diff(alpha, dirv, recv, rlen, dlen, volume)
         ibs = ibs + 1
      end do
      if (ibs > niter) then
         stat = 4
      end if
   end if

   if (stat /= 0) then
      alpha = 0.25_wp
   end if

end subroutine search_alpha


!> Return cutoff for reciprocal contributions
function get_rec_cutoff(alpha, volume, conv) result(x)
   !> Parameter of Ewald summation
   real(wp), intent(in) :: alpha
   !> Volume of the unit cell
   real(wp), intent(in) :: volume
   !> Tolerance value
   real(wp), intent(in) :: conv
   !> Magnitude of reciprocal vector
   real(wp) :: x

   class(term_type), allocatable :: term

   term = rec_3d_term()
   x = search_cutoff(term, alpha, volume, conv)

end function get_rec_cutoff


!> Return cutoff for real-space contributions
function get_dir_cutoff(alpha, conv) result(x)
   !> Parameter of Ewald summation
   real(wp), intent(in) :: alpha
   !> Tolerance for Ewald summation
   real(wp), intent(in) :: conv
   !> Magnitude of real-space vector
   real(wp) :: x

   real(wp), parameter :: volume = 0.0_wp
   class(term_type), allocatable :: term

   term = dir_term()
   x = search_cutoff(term, alpha, volume, conv)

end function get_dir_cutoff


!> Search for cutoff value of interaction term
function search_cutoff(term, alpha, volume, conv) result(x)
   !> Interaction term
   class(term_type), intent(in) :: term
   !> Parameter of Ewald summation
   real(wp), intent(in) :: alpha
   !> Volume of the unit cell
   real(wp), intent(in) :: volume
   !> Tolerance value
   real(wp), intent(in) :: conv
   !> Magnitude of reciprocal vector
   real(wp) :: x

   real(wp), parameter :: init = sqrt(epsilon(0.0_wp))
   integer, parameter :: miter = 30
   real(wp) :: xl, xr, yl, yr, y
   integer :: iter

   x = init
   y = term%get_value(x, alpha, volume)
   do while (y > conv .and. x <= huge(1.0_wp))
      x = 2.0_wp * x
      y = term%get_value(x, alpha, volume)
   end do

   xl = 0.5_wp * x
   yl = term%get_value(xl, alpha, volume)
   xr = x
   yr = y

   do iter = 1, miter
      if (yl - yr <= conv) exit
      x = 0.5_wp * (xl + xr)
      y = term%get_value(x, alpha, volume)
      if (y >= conv) then
         xl = x
         yl = y
      else
         xr = x
         yr = y
      end if
   end do

end function search_cutoff


!> Returns the difference in the decrease of the real and reciprocal parts of the
!> Ewald sum. In order to make the real space part shorter than the reciprocal
!> space part, the values are taken at different distances for the real and the
!> reciprocal space parts.
pure function rec_dir_diff(alpha, dirv, recv, rlen, dlen, volume) result(diff)
   !> Parameter for the Ewald summation
   real(wp), intent(in) :: alpha
   !> Procedure pointer to real-space routine
   class(term_type), intent(in) :: dirv
   !> Procedure pointer to reciprocal routine
   class(term_type), intent(in) :: recv
   !> Length of the shortest reciprocal space vector in the sum
   real(wp), intent(in) :: rlen
   !> Length of the shortest real space vector in the sum
   real(wp), intent(in) :: dlen
   !> Volume of the real space unit cell
   real(wp), intent(in) :: volume
   !> Difference between changes in the two terms
   real(wp) :: diff

   diff = ((recv%get_value(4*rlen, alpha, volume) - recv%get_value(5*rlen, alpha, volume))) &
      & - (dirv%get_value(2*dlen, alpha, volume) - dirv%get_value(3*dlen, alpha, volume))

end function rec_dir_diff


!> Returns the max. value of a term in the reciprocal space part of the Ewald
!> summation for a given vector length.
pure function rec_3d_value(self, dist, alpha, vol) result(rval)
   !> Instance of interaction
   class(rec_3d_term), intent(in) :: self
   !> Length of the reciprocal space vector
   real(wp), intent(in) :: dist
   !> Parameter of the Ewald summation
   real(wp), intent(in) :: alpha
   !> Volume of the real space unit cell
   real(wp), intent(in) :: vol
   !> Reciprocal term
   real(wp) :: rval

   rval = 4.0_wp*pi*(exp(-0.25_wp*dist*dist/(alpha**2))/(vol*dist*dist))

end function rec_3d_value


!> Returns the max. value of a term in the reciprocal space part of the Ewald
!> summation for a given vector length.
pure function rec_3d_mp_value(self, dist, alpha, vol) result(rval)
   !> Instance of interaction
   class(rec_3d_mp_term), intent(in) :: self
   !> Length of the reciprocal space vector
   real(wp), intent(in) :: dist
   !> Parameter of the Ewald summation
   real(wp), intent(in) :: alpha
   !> Volume of the real space unit cell
   real(wp), intent(in) :: vol
   !> Reciprocal term
   real(wp) :: rval

   real(wp) :: g2

   g2 = dist*dist

   rval = 4.0_wp*pi*(exp(-0.25_wp*g2/(alpha**2))/vol)

end function rec_3d_mp_value


!> Direct space interaction at specified distance
pure function dir_value(self, dist, alpha, vol) result(val)
   !> Instance of interaction
   class(dir_term), intent(in) :: self
   !> Distance between the two atoms
   real(wp), intent(in) :: dist
   !> Parameter of the Ewald summation
   real(wp), intent(in) :: alpha
   !> Volume of the real space unit cell
   real(wp), intent(in) :: vol
   !> Value of the interaction
   real(wp) :: val

   val = erfc(alpha*dist)/dist
end function dir_value

!> Direct space interaction at specified distance
pure function dir_mp_value(self, dist, alpha, vol) result(val)
   !> Instance of interaction
   class(dir_mp_term), intent(in) :: self
   !> Distance between the two atoms
   real(wp), intent(in) :: dist
   !> Parameter of the Ewald summation
   real(wp), intent(in) :: alpha
   !> Volume of the real space unit cell
   real(wp), intent(in) :: vol
   !> Value of the interaction
   real(wp) :: val

   real(wp) :: arg

   arg = alpha * dist

   val = (2/sqrtpi*arg*exp(-arg*arg) + erfc(arg))/dist**3
end function dir_mp_value

end module tblite_coulomb_ewald
