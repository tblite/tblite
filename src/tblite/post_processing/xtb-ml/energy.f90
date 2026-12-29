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

!> @file tblite/post-processing/xtb-ml/energy.f90
!> Energy-based xTB-ML features
module tblite_post_processing_xtbml_energy
   use mctc_env, only : wp, error_type
   use mctc_io, only : structure_type
   use tblite_container_cache, only : container_cache
   use tblite_container_list, only : cache_list, container_list
   use tblite_container_type, only : container_type
   use tblite_disp_d3, only : d3_dispersion, new_d3_dispersion
   use tblite_disp_d4, only : d4_dispersion
   use tblite_double_dictionary, only : double_dictionary_type
   use tblite_external_field, only : electric_field
   use tblite_integral_type, only : integral_type
   use tblite_post_processing_xtbml_cache, only : xtbml_cache
   use tblite_post_processing_xtbml_convolution, only : xtbml_convolution
   use tblite_post_processing_xtbml_features, only : xtbml_feature_type
   use tblite_scf_iterator, only : get_electronic_energy, get_electronic_entropy, reduce
   use tblite_solvation_alpb, only : alpb_solvation
   use tblite_solvation_cds, only : cds_solvation
   use tblite_solvation_ddx, only : ddx_solvation
   use tblite_solvation_shift, only : shift_solvation
   use tblite_spin, only : spin_polarization
   use tblite_wavefunction_type, only : wavefunction_type
   use tblite_xtb_cache, only : xtb_cache
   use tblite_xtb_calculator, only : xtb_calculator
   implicit none
   private

   public :: xtbml_energy_features, new_xtbml_energy_features

   !> Energy-based xTB-ML features
   type, extends(xtbml_feature_type) :: xtbml_energy_features

   contains
      !> Compute xtb-ML energy-based features
      procedure :: compute_features
      !> Compute extended xtb-ML energy-based features with convolution
      procedure :: compute_extended
   end type xtbml_energy_features

   character(len=*), parameter :: label = "energy-based features"

contains


!> Factory for new energy-based xTB-ML feature container
subroutine new_xtbml_energy_features(self)
   !> Instance of the xTB-ML energy features
   class(xtbml_energy_features), intent(out) :: self

   self%label = label

end subroutine new_xtbml_energy_features


!> Compute energy-based features
!> all contributions to the molecular energy are computed here
!> and stored in the feature container
subroutine compute_features(self, mol, wfn, ints, calc, cache, mlcache, &
   & dict, n_features, error)
   !> Instance of the xTB-ML energy features
   class(xtbml_energy_features), intent(in) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Wavefunction strcuture data
   type(wavefunction_type), intent(in) :: wfn
   !> Integral container
   type(integral_type), intent(in) :: ints
   !> Single-point calculator
   type(xtb_calculator), intent(in) :: calc
   !> Reference data of the single point
   type(xtb_cache), intent(inout) :: cache
   !> Cache for xTB-ML features
   type(xtbml_cache), intent(inout) :: mlcache
   !> Dictionary for storing results
   type(double_dictionary_type), intent(inout) :: dict
   !> Number of features
   integer, intent(inout) :: n_features
   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer :: spin, ic, jc
   real(wp) :: ts, stmp
   type(d3_dispersion), allocatable :: d3
   real(wp), allocatable :: tmp_energy(:), e_ao(:), e_disp_tot(:), e_disp_ATM(:)
   real(wp), allocatable :: tot_energy(:)

   allocate(e_ao(calc%bas%nao), source=0.0_wp)
   allocate(tmp_energy(mol%nat), tot_energy(mol%nat), source=0.0_wp)
   call get_electronic_energy(ints%hamiltonian, wfn%density, e_ao)
   call reduce(tmp_energy, e_ao, calc%bas%ao2at)
   call dict%add_entry("E_eht", tmp_energy)
   n_features = n_features + 1
   tot_energy = tmp_energy

   ts = 0.0_wp
   do spin = 1, 2
      call get_electronic_entropy(wfn%focc(:, spin), wfn%kt, stmp)
      ts = ts + stmp
   end do
   tmp_energy(:) = ts / real(mol%nat, wp)
   call dict%add_entry("E_ts", tmp_energy)
   n_features = n_features + 1
   tot_energy = tot_energy + tmp_energy
   tmp_energy = 0.0_wp

   if (allocated(calc%repulsion)) then
      associate(cont => calc%repulsion)
         call cont%get_engrad(mol, cache%rcache, tmp_energy)
         call dict%add_entry("E_rep", tmp_energy)
         n_features = n_features + 1
      end associate
   end if

   tot_energy = tot_energy + tmp_energy
   tmp_energy = 0.0_wp
   if (allocated(calc%coulomb)) then
      associate(cont => calc%coulomb)
         if (allocated(cont%es2)) then
            call cont%es2%get_energy(mol, cache%ccache, wfn, tmp_energy)
         end if
         if (allocated(cont%es3)) then
            call cont%es3%get_energy(mol, cache%ccache, wfn, tmp_energy)
         end if
         tot_energy = tot_energy + tmp_energy
         call dict%add_entry("E_ies_ixc", tmp_energy)
         n_features = n_features + 1
         if (allocated(cont%aes2)) then
            tmp_energy = 0.0_wp
            call cont%aes2%get_energy_axc(mol, wfn, tmp_energy)
            call dict%add_entry("E_axc", tmp_energy)
            n_features = n_features + 1
            tot_energy = tot_energy + tmp_energy
            tmp_energy = 0.0_wp
            call cont%aes2%get_energy_aes(mol, cache%ccache, wfn, tmp_energy)
            call dict%add_entry("E_aes", tmp_energy)
            n_features = n_features + 1
            tot_energy = tot_energy + tmp_energy
         end if
      end associate
   end if

   tmp_energy = 0.0_wp
   if (allocated(calc%halogen)) then
      associate(cont => calc%halogen)
         call cont%get_engrad(mol, cache%hcache, tmp_energy)
         call dict%add_entry("E_hx", tmp_energy)
         n_features = n_features + 1
      end associate
   end if

   tot_energy = tot_energy + tmp_energy
   tmp_energy = 0.0_wp
   if (allocated(calc%dispersion)) then
      associate(cont => calc%dispersion)
         select type(cont)
         type is (d3_dispersion)
            allocate(e_disp_tot(mol%nat), e_disp_ATM(mol%nat), source=0.0_wp)
            call cont%get_engrad(mol, cache%dcache, e_disp_tot)

            allocate(d3)
            call new_d3_dispersion(d3, mol, s6=0.0_wp, s8=0.0_wp, a1=cont%param%a1, &
               & a2=cont%param%a2, s9=cont%param%s9, error=error, &
               & disp2_width=cont%cutoff%width2, disp3_width=cont%cutoff%width3)
            if (allocated(error)) return
            call d3%get_engrad(mol, cache%dcache, e_disp_ATM)
            call dict%add_entry("E_disp2", e_disp_tot-e_disp_ATM)
            call dict%add_entry("E_disp3", e_disp_ATM)
            n_features = n_features + 2
            tmp_energy = e_disp_tot
         type is (d4_dispersion)
            allocate(e_disp_tot(mol%nat), e_disp_ATM(mol%nat), source=0.0_wp)
            call cont%get_engrad(mol, cache%dcache, e_disp_ATM)
            call cont%get_energy(mol, cache%dcache, wfn, e_disp_tot)
            call dict%add_entry("E_disp2", e_disp_tot)
            call dict%add_entry("E_disp3", e_disp_ATM)
            n_features = n_features + 2
            tmp_energy = e_disp_tot + e_disp_ATM
         end select
      end associate
   end if

   tot_energy = tot_energy + tmp_energy
   if (allocated(calc%interactions)) then
      select type (caches => cache%icache%raw)
      type is (cache_list)
         do ic = 1, calc%interactions%nc
            if (.not. allocated(calc%interactions%list(ic)%raw)) cycle
            select type (cont => calc%interactions%list(ic)%raw)
            type is (container_list)
               ! Unpack nested container list (e.g. C/Python solvation API)
               select type (subcaches => caches%list(ic)%raw)
               type is (cache_list)
                  do jc = 1, cont%nc
                     if (allocated(cont%list(jc)%raw)) then
                        call collect_interaction_energy(cont%list(jc)%raw, mol, &
                           & subcaches%list(jc), wfn, dict, n_features, tot_energy)
                     end if
                  end do
               end select
            class default
               call collect_interaction_energy(cont, mol, caches%list(ic), &
                  & wfn, dict, n_features, tot_energy)
            end select
         end do
      end select
   end if

   call dict%add_entry("E_tot", tot_energy)
   call dict%add_entry("w_tot", tot_energy/sum(tot_energy))
   n_features = n_features + 2

end subroutine compute_features


!> Evaluate and record energy contributions of a single interaction container
subroutine collect_interaction_energy(cont, mol, cache, wfn, dict, n_features, &
   & tot_energy)
   !> Interaction container to evaluate
   class(container_type), intent(in) :: cont
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Container cache for this interaction
   type(container_cache), intent(inout) :: cache
   !> Wavefunction data
   type(wavefunction_type), intent(in) :: wfn
   !> Dictionary for storing results
   type(double_dictionary_type), intent(inout) :: dict
   !> Number of features
   integer, intent(inout) :: n_features
   !> Running sum of atom-resolved energies
   real(wp), intent(inout) :: tot_energy(:)

   real(wp), allocatable :: tmp_energy(:)

   allocate(tmp_energy(mol%nat), source=0.0_wp)

   select type (cont)
   type is (alpb_solvation)
      call cont%get_energy(mol, cache, wfn, tmp_energy)
      call dict%add_entry("E_solv_elec", tmp_energy)
      n_features = n_features + 1
      tot_energy(:) = tot_energy + tmp_energy
   type is (ddx_solvation)
      call cont%get_energy(mol, cache, wfn, tmp_energy)
      call dict%add_entry("E_solv_elec", tmp_energy)
      n_features = n_features + 1
      tot_energy(:) = tot_energy + tmp_energy
   type is (cds_solvation)
      call cont%get_engrad(mol, cache, tmp_energy)
      call dict%add_entry("E_solv_sasa", tmp_energy)
      n_features = n_features + 1
      tot_energy(:) = tot_energy + tmp_energy
      if (allocated(cont%hbond)) then
         tmp_energy(:) = 0.0_wp
         call cont%get_energy(mol, cache, wfn, tmp_energy)
         call dict%add_entry("E_solv_hb", tmp_energy)
         n_features = n_features + 1
         tot_energy(:) = tot_energy + tmp_energy
      end if
   type is (shift_solvation)
      call cont%get_engrad(mol, cache, tmp_energy)
      call dict%add_entry("E_solv_shift", tmp_energy)
      n_features = n_features + 1
      tot_energy(:) = tot_energy + tmp_energy
   type is (spin_polarization)
      call cont%get_energy(mol, cache, wfn, tmp_energy)
      call dict%add_entry("E_spin", tmp_energy)
      n_features = n_features + 1
      tot_energy(:) = tot_energy + tmp_energy
   type is (electric_field)
      call cont%get_energy(mol, cache, wfn, tmp_energy)
      call dict%add_entry("E_efield", tmp_energy)
      n_features = n_features + 1
      tot_energy(:) = tot_energy + tmp_energy
   class default
      call cont%get_engrad(mol, cache, tmp_energy)
      call cont%get_energy(mol, cache, wfn, tmp_energy)
      call dict%add_entry(cont%info(0, ""), tmp_energy)
      n_features = n_features + 1
      tot_energy(:) = tot_energy + tmp_energy
   end select

end subroutine collect_interaction_energy


!> Compute extended energy-based features, empty for now
subroutine compute_extended(self, mol, wfn, ints, calc, cache, mlcache, &
   & convolution, dict, n_features, error)
   !> Instance of the xTB-ML energy features
   class(xtbml_energy_features), intent(in) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Wavefunction strcuture data
   type(wavefunction_type), intent(in) :: wfn
   !> Integral container
   type(integral_type), intent(in) :: ints
   !> Single-point calculator
   type(xtb_calculator), intent(in) :: calc
   !> Reference data of the single point
   type(xtb_cache), intent(inout) :: cache
   !> Cache for xTB-ML features
   type(xtbml_cache), intent(inout) :: mlcache
   !> Convolution container
   type(xtbml_convolution), intent(in) :: convolution
   !> Dictionary for storing results
   type(double_dictionary_type), intent(inout) :: dict
   !> Number of features
   integer, intent(inout) :: n_features
   !> Error handling
   type(error_type), allocatable, intent(out) :: error
end subroutine compute_extended

end module tblite_post_processing_xtbml_energy
