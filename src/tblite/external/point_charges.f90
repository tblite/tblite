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

!> @file tblite/external/point_charges.f90
!> Provides the interaction with an external set of point charges

!> Electrostatic embedding of the tight-binding Hamiltonian in external charges
module tblite_external_point_charges
   use mctc_env, only : error_type, fatal_error, wp
   use mctc_io, only : structure_type
   use tblite_basis_type, only : basis_type
   use tblite_container_cache, only : container_cache
   use tblite_container_list, only : cache_list
   use tblite_container_type, only : container_type
   use tblite_coulomb_charge_effective, only : average_interface, effective_coulomb
   use tblite_coulomb_charge_type, only : coulomb_charge_type
   use tblite_partition, only : owns_index
   use tblite_scf_info, only : scf_info, shell_resolved
   use tblite_scf_potential, only : potential_type
   use tblite_wavefunction_type, only : wavefunction_type
   implicit none
   private

   public :: new_point_charges, new_xtb_point_charges, get_point_charge_gradient

   !> Interaction of the shell charges with an external set of point charges
   type, public, extends(container_type) :: point_charges
      !> Charge of each external point charge
      real(wp), allocatable :: charge(:)
      !> Cartesian coordinates of each external point charge
      real(wp), allocatable :: xyz(:, :)
      !> Chemical hardness of each external point charge
      real(wp), allocatable :: hardness(:)
      !> Chemical hardness of each shell in the basis set
      real(wp), allocatable :: shell_hardness(:)
      !> Atom each shell in the basis set is centered on
      integer, allocatable :: shell_atom(:)
      !> Exponent of the Coulomb kernel
      real(wp) :: gexp = 2.0_wp
      !> Averaging function for the hardness of a shell and a point charge
      procedure(average_interface), pointer, nopass :: average => null()
   contains
      !> Update container cache
      procedure :: update
      !> Return dependency on density
      procedure :: variable_info
      !> Get interaction energy of the shell charges with the point charges
      procedure :: get_energy
      !> Get potential shift on the shell charges
      procedure :: get_potential
      !> Get gradient of the potential shift (empty)
      procedure :: get_potential_gradient
      !> Get derivatives with respect to the atomic and point-charge positions
      procedure :: get_gradient
   end type point_charges


   !> Restart data of the point-charge interaction
   type :: pc_cache
      !> Derivative of the interaction energy w.r.t. the point-charge positions
      real(wp), allocatable :: gradient(:, :)
   end type pc_cache


   !> Identifier for container
   character(len=*), parameter :: label = "external point charges"

   !> Point charges closer than this distance to an atom are placed on top of it
   real(wp), parameter :: eps = sqrt(epsilon(0.0_wp))


contains


!> Create new point-charge interaction container
subroutine new_point_charges(self, charge, xyz, hardness, shell_hardness, &
      & shell_atom, gexp, average)
   !> Instance of the point-charge container
   type(point_charges), intent(out) :: self
   !> Charge of each external point charge
   real(wp), intent(in) :: charge(:)
   !> Cartesian coordinates of each external point charge
   real(wp), intent(in) :: xyz(:, :)
   !> Chemical hardness of each external point charge
   real(wp), intent(in) :: hardness(:)
   !> Chemical hardness of each shell in the basis set
   real(wp), intent(in) :: shell_hardness(:)
   !> Atom each shell in the basis set is centered on
   integer, intent(in) :: shell_atom(:)
   !> Exponent of the Coulomb kernel
   real(wp), intent(in) :: gexp
   !> Averaging function for the hardness of a shell and a point charge
   procedure(average_interface) :: average

   self%charge = charge
   self%xyz = xyz
   self%hardness = hardness
   self%shell_hardness = shell_hardness
   self%shell_atom = shell_atom
   self%gexp = gexp
   self%average => average
   self%label = label
end subroutine new_point_charges


!> Create point-charge interaction container for an xTB Hamiltonian, the
!> shell hardnesses, the kernel exponent and the averaging function are taken
!> from the isotropic electrostatics of the respective parametrization
subroutine new_xtb_point_charges(self, mol, bas, es2, charge, xyz, hardness, error)
   !> Instance of the point-charge container
   type(point_charges), intent(out) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Basis set information
   type(basis_type), intent(in) :: bas
   !> Isotropic second-order electrostatics of the Hamiltonian
   class(coulomb_charge_type), intent(in) :: es2
   !> Charge of each external point charge
   real(wp), intent(in) :: charge(:)
   !> Cartesian coordinates of each external point charge
   real(wp), intent(in) :: xyz(:, :)
   !> Chemical hardness of each external point charge
   real(wp), intent(in) :: hardness(:)
   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer :: iat, izp, ish, jsh
   real(wp), allocatable :: shell_hardness(:)

   if (any(mol%periodic)) then
      call fatal_error(error, "External point charges are not available for periodic systems")
      return
   end if

   if (size(xyz, 2) /= size(charge) .or. size(hardness) /= size(charge)) then
      call fatal_error(error, "Coordinates and hardnesses must be given for every point charge")
      return
   end if

   select type(es2)
   type is(effective_coulomb)
      ! averaging a hardness with itself returns the hardness of the shell again
      allocate(shell_hardness(bas%nsh))
      do ish = 1, bas%nsh
         iat = bas%sh2at(ish)
         izp = mol%id(iat)
         jsh = 1
         if (es2%shell_resolved) jsh = ish - bas%ish_at(iat)
         shell_hardness(ish) = es2%hubbard(jsh, jsh, izp, izp)
      end do
      call new_point_charges(self, charge, xyz, hardness, shell_hardness, &
         & bas%sh2at, es2%gexp, es2%average)
   class default
      call fatal_error(error, "External point charges require an effective Coulomb operator")
   end select
end subroutine new_xtb_point_charges


!> Update container cache
subroutine update(self, mol, cache)
   !> Instance of the point-charge container
   class(point_charges), intent(in) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Reusable data container
   type(container_cache), intent(inout) :: cache
end subroutine update


!> Return dependency on density
pure function variable_info(self) result(info)
   !> Instance of the point-charge container
   class(point_charges), intent(in) :: self
   !> Information on the required potential data
   type(scf_info) :: info

   info = scf_info(charge=shell_resolved)
end function variable_info


!> Interaction kernel of a shell charge and a point charge
pure function get_kernel(self, ish, ipc, r) result(gamma)
   !> Instance of the point-charge container
   class(point_charges), intent(in) :: self
   !> Index of the shell in the basis set
   integer, intent(in) :: ish
   !> Index of the external point charge
   integer, intent(in) :: ipc
   !> Distance between the shell center and the point charge
   real(wp), intent(in) :: r
   !> Value of the interaction kernel
   real(wp) :: gamma

   real(wp) :: gam

   gam = self%average(self%shell_hardness(ish), self%hardness(ipc))
   gamma = 1.0_wp/(r**self%gexp + gam**(-self%gexp))**(1.0_wp/self%gexp)
end function get_kernel


!> Get potential shift on the shell charges
subroutine get_potential(self, mol, cache, wfn, pot)
   !> Instance of the point-charge container
   class(point_charges), intent(in) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Reusable data container
   type(container_cache), intent(inout) :: cache
   !> Wavefunction data
   type(wavefunction_type), intent(in) :: wfn
   !> Density dependent potential
   type(potential_type), intent(inout) :: pot

   integer :: ish, ipc
   real(wp) :: r

   ! the external charges couple to every shell, the first part carries them whole
   if (.not.owns_index(self%partition, 1)) return

   do ish = 1, size(self%shell_hardness)
      do ipc = 1, size(self%charge)
         r = norm2(mol%xyz(:, self%shell_atom(ish)) - self%xyz(:, ipc))
         pot%vsh(ish, 1) = pot%vsh(ish, 1) + self%charge(ipc)*get_kernel(self, ish, ipc, r)
      end do
   end do
end subroutine get_potential


!> Get gradient of the potential shift (empty)
subroutine get_potential_gradient(self, mol, cache, wfn, pot)
   !> Instance of the point-charge container
   class(point_charges), intent(in) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Reusable data container
   type(container_cache), intent(inout) :: cache
   !> Wavefunction data
   type(wavefunction_type), intent(in) :: wfn
   !> Density dependent potential
   type(potential_type), intent(inout) :: pot
end subroutine get_potential_gradient


!> Get interaction energy of the shell charges with the point charges
subroutine get_energy(self, mol, cache, wfn, energies)
   !> Instance of the point-charge container
   class(point_charges), intent(in) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Reusable data container
   type(container_cache), intent(inout) :: cache
   !> Wavefunction data
   type(wavefunction_type), intent(in) :: wfn
   !> Interaction energy of every atom
   real(wp), intent(inout) :: energies(:)

   integer :: iat, ish, ipc
   real(wp) :: r

   if (.not.owns_index(self%partition, 1)) return

   do ish = 1, size(self%shell_hardness)
      iat = self%shell_atom(ish)
      do ipc = 1, size(self%charge)
         r = norm2(mol%xyz(:, iat) - self%xyz(:, ipc))
         energies(iat) = energies(iat) &
            & + wfn%qsh(ish, 1)*self%charge(ipc)*get_kernel(self, ish, ipc, r)
      end do
   end do
end subroutine get_energy


!> Get derivatives with respect to the atomic and point-charge positions, the
!> latter are stored in the cache and retrieved with #get_point_charge_gradient
subroutine get_gradient(self, mol, cache, wfn, gradient, sigma)
   !> Instance of the point-charge container
   class(point_charges), intent(in) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Reusable data container
   type(container_cache), intent(inout) :: cache
   !> Wavefunction data
   type(wavefunction_type), intent(in) :: wfn
   !> Molecular gradient of the interaction energy
   real(wp), contiguous, intent(inout) :: gradient(:, :)
   !> Strain derivatives of the interaction energy
   real(wp), contiguous, intent(inout) :: sigma(:, :)

   integer :: iat, ish, ipc
   real(wp) :: vec(3), r, dG(3)
   type(pc_cache), pointer :: ptr

   call taint(cache, ptr)
   if (allocated(ptr%gradient)) deallocate(ptr%gradient)
   allocate(ptr%gradient(3, size(self%charge)), source=0.0_wp)

   if (.not.owns_index(self%partition, 1)) return

   do ish = 1, size(self%shell_hardness)
      iat = self%shell_atom(ish)
      do ipc = 1, size(self%charge)
         vec(:) = mol%xyz(:, iat) - self%xyz(:, ipc)
         r = norm2(vec)
         ! a point charge on top of an atom still yields a finite energy,
         ! but there is no direction left to differentiate along
         if (r < eps) cycle
         dG(:) = -wfn%qsh(ish, 1)*self%charge(ipc)*vec*r**(self%gexp - 2.0_wp) &
            & *get_kernel(self, ish, ipc, r)**(self%gexp + 1.0_wp)
         gradient(:, iat) = gradient(:, iat) + dG
         ptr%gradient(:, ipc) = ptr%gradient(:, ipc) - dG
      end do
   end do
end subroutine get_gradient


!> Retrieve the derivative with respect to the point-charge positions from a
!> container cache, the gradients of all point-charge containers are collected
recursive subroutine get_point_charge_gradient(cache, gradient)
   !> Reusable data container of a container or a container list
   type(container_cache), intent(inout) :: cache
   !> Derivative of the interaction energy w.r.t. the point-charge positions
   real(wp), allocatable, intent(inout) :: gradient(:, :)

   integer :: ic
   type(cache_list), pointer :: list
   type(pc_cache), pointer :: ptr

   call view_list(cache, list)
   if (associated(list)) then
      if (allocated(list%list)) then
         do ic = 1, size(list%list)
            call get_point_charge_gradient(list%list(ic), gradient)
         end do
      end if
      return
   end if

   call view(cache, ptr)
   if (.not.associated(ptr)) return
   if (.not.allocated(ptr%gradient)) return
   call append(gradient, ptr%gradient)
end subroutine get_point_charge_gradient


!> Append a block of point-charge gradients to the collected gradients
pure subroutine append(gradient, grad_block)
   !> Collected derivatives w.r.t. the point-charge positions
   real(wp), allocatable, intent(inout) :: gradient(:, :)
   !> Derivatives contributed by a single container
   real(wp), intent(in) :: grad_block(:, :)

   real(wp), allocatable :: tmp(:, :)
   integer :: offset

   if (.not.allocated(gradient)) then
      gradient = grad_block
      return
   end if

   offset = size(gradient, 2)
   allocate(tmp(3, offset + size(grad_block, 2)))
   tmp(:, :offset) = gradient
   tmp(:, offset+1:) = grad_block
   call move_alloc(tmp, gradient)
end subroutine append


!> Inspect container cache and reallocate it if necessary
subroutine taint(cache, ptr)
   !> Instance of the container cache
   type(container_cache), target, intent(inout) :: cache
   !> Reference to the point-charge cache
   type(pc_cache), pointer, intent(out) :: ptr

   if (allocated(cache%raw)) then
      call view(cache, ptr)
      if (associated(ptr)) return
      deallocate(cache%raw)
   end if

   if (.not.allocated(cache%raw)) then
      block
         type(pc_cache), allocatable :: tmp
         allocate(tmp)
         call move_alloc(tmp, cache%raw)
      end block
   end if

   call view(cache, ptr)
end subroutine taint


!> Return reference to the point-charge cache after resolving its type
subroutine view(cache, ptr)
   !> Instance of the container cache
   type(container_cache), target, intent(inout) :: cache
   !> Reference to the point-charge cache
   type(pc_cache), pointer, intent(out) :: ptr

   nullify(ptr)
   select type(target => cache%raw)
   type is(pc_cache)
      ptr => target
   end select
end subroutine view


!> Return reference to a cache list after resolving its type
subroutine view_list(cache, ptr)
   !> Instance of the container cache
   type(container_cache), target, intent(inout) :: cache
   !> Reference to the cache list
   type(cache_list), pointer, intent(out) :: ptr

   nullify(ptr)
   select type(target => cache%raw)
   type is(cache_list)
      ptr => target
   end select
end subroutine view_list


end module tblite_external_point_charges
