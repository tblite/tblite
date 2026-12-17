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

!> @file tblite/xtb/cache.f90
!> Provides a cache for the reference data of a single point calculation

!> Data container for the geometry-dependent data of a single point calculation,
!> kept for the gradient and the post-processing
module tblite_xtb_cache
   use mctc_env, only : wp
   use tblite_adjlist, only : adjacency_list
   use tblite_container_cache, only : container_cache
   implicit none
   private


   !> Reference data of a single point calculation
   type, public :: xtb_cache
      !> Reference data for repulsion containers
      type(container_cache) :: rcache
      !> Reference data for Coulomb and tight-binding interactions
      type(container_cache) :: ccache
      !> Reference data for the halogen bonding correction
      type(container_cache) :: hcache
      !> Reference data for dispersion interactions
      type(container_cache) :: dcache
      !> Reference data for interaction containers
      type(container_cache) :: icache

      !> Real-space cutoff of the Hamiltonian integrals
      real(wp) :: cutoff = 0.0_wp
      !> Lattice points within the cutoff of the Hamiltonian integrals
      real(wp), allocatable :: lattr(:, :)
      !> Neighbour list of the Hamiltonian integrals
      type(adjacency_list) :: list
      !> Coordination numbers of the Hamiltonian
      real(wp), allocatable :: cn(:)
      !> Coordination number derivatives w.r.t. the positions
      real(wp), allocatable :: dcndr(:, :, :)
      !> Coordination number derivatives w.r.t. the strain
      real(wp), allocatable :: dcndL(:, :, :)
      !> Shell-resolved self-energies
      real(wp), allocatable :: selfenergy(:)
      !> Coordination number derivatives of the self-energies
      real(wp), allocatable :: dsedcn(:)
   end type xtb_cache

end module tblite_xtb_cache
