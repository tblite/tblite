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

!> @file tblite/wavefunction/guess.f90
!> Provides guesses for the wavefunction

!> Implementation of the guess wavefunctions
module tblite_wavefunction_guess
   use mctc_env, only : wp, error_type
   use mctc_io, only : structure_type
   use multicharge, only : mchrg_model_type, get_eeq_charges, get_eeqbc_charges
   use tblite_ceh_ceh, only : new_ceh_calculator
   use tblite_ceh_singlepoint, only : ceh_singlepoint
   use tblite_container_type, only : container_type
   use tblite_context, only : context_type
   use tblite_external_field, only : electric_field
   use tblite_wavefunction_type, only : wavefunction_type, new_wavefunction
   use tblite_xtb_calculator, only : xtb_calculator
   use tblite_xtb_h0, only : get_occupation
   implicit none
   private

   public :: sad_guess, eeq_guess, eeqbc_guess, ceh_guess, shell_partition

   !> Default electronic temperature of the CEH guess, 4000 K in hartree
   real(wp), parameter, public :: ceh_guess_etemp = 4000.0_wp * 3.166808578545117e-06_wp
   interface sad_guess
      module procedure sad_guess_qat
      module procedure sad_guess_qsh
   end interface sad_guess

   interface eeq_guess
      module procedure eeq_guess_qat
      module procedure eeq_guess_qsh
   end interface eeq_guess

   interface eeqbc_guess
      module procedure eeqbc_guess_qat
      module procedure eeqbc_guess_qsh
   end interface eeqbc_guess

   interface ceh_guess
      module procedure ceh_guess_qat
      module procedure ceh_guess_qsh
   end interface ceh_guess

contains

subroutine sad_guess_qat(mol, charges, dpat)
   type(structure_type), intent(in) :: mol
   real(wp), intent(inout) :: charges(:), dpat(:, :)

   dpat(:, :) = 0.0_wp
   charges = mol%charge / mol%nat
end subroutine sad_guess_qat

subroutine sad_guess_qsh(mol, calc, wfn)
   type(structure_type), intent(in) :: mol
   type(xtb_calculator), intent(in) :: calc
   type(wavefunction_type), intent(inout) :: wfn

   call sad_guess_qat(mol, wfn%qat(:, 1), wfn%dpat(:, :, 1))
   call shell_partition(mol, calc, wfn)
end subroutine sad_guess_qsh

subroutine eeq_guess_qat(mol, charges, dpat, error)
   type(structure_type), intent(in) :: mol
   real(wp), intent(inout) :: charges(:), dpat(:, :)
   type(error_type), intent(out), allocatable :: error

   dpat(:, :) = 0.0_wp
   call get_eeq_charges(mol, error, charges)
end subroutine eeq_guess_qat

subroutine eeq_guess_qsh(mol, calc, wfn, error)
   type(structure_type), intent(in) :: mol
   type(xtb_calculator), intent(in) :: calc
   type(wavefunction_type), intent(inout) :: wfn
   type(error_type), intent(out), allocatable :: error

   call eeq_guess_qat(mol, wfn%qat(:, 1), wfn%dpat(:, :, 1), error)
   call shell_partition(mol, calc, wfn)
end subroutine eeq_guess_qsh

subroutine eeqbc_guess_qat(mol, charges, dpat, error)
   type(structure_type), intent(in) :: mol
   real(wp), intent(inout) :: charges(:), dpat(:, :)
   type(error_type), intent(out), allocatable :: error

   dpat(:, :) = 0.0_wp
   call get_eeqbc_charges(mol, error, charges)
end subroutine eeqbc_guess_qat

subroutine eeqbc_guess_qsh(mol, calc, wfn, error)
   type(structure_type), intent(in) :: mol
   type(xtb_calculator), intent(in) :: calc
   type(wavefunction_type), intent(inout) :: wfn
   type(error_type), intent(out), allocatable :: error

   call eeqbc_guess_qat(mol, wfn%qat(:, 1), wfn%dpat(:, :, 1), error)
   call shell_partition(mol, calc, wfn)
end subroutine eeqbc_guess_qsh

subroutine ceh_guess_qat(ctx, mol, charges, dpat, accuracy, error, efield, etemp, &
      & verbosity)

   !> Calculation context
   type(context_type), intent(inout) :: ctx

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Atomic charges
   real(wp), intent(inout) :: charges(:)

   !> Atomic dipole moments
   real(wp), intent(inout) :: dpat(:, :)

   !> Accuracy for the CEH calculation
   real(wp), intent(in) :: accuracy

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Electric field in atomic units
   real(wp), intent(in), optional :: efield(:)

   !> Electronic temperature of the CEH calculation in hartree, default 4000 K
   real(wp), intent(in), optional :: etemp

   !> Verbosity of the CEH calculation
   integer, intent(in), optional :: verbosity

   type(xtb_calculator) :: calc_ceh
   type(wavefunction_type) :: wfn_ceh
   class(container_type), allocatable :: cont
   real(wp) :: kt

   kt = ceh_guess_etemp
   if (present(etemp)) kt = etemp

   call new_ceh_calculator(calc_ceh, mol, error)
   if (allocated(error)) return

   call new_wavefunction(wfn_ceh, mol%nat, calc_ceh%bas%nsh, calc_ceh%bas%nao, 1, kt)
   if (present(efield)) then
      cont = electric_field(efield)
      call calc_ceh%push_back(cont)
   end if
   call calc_ceh%set_partition(ctx%partition)

   call ceh_singlepoint(ctx, calc_ceh, mol, wfn_ceh, accuracy, verbosity)
   if (ctx%failed()) then
      call ctx%get_error(error)
      error%message = "CEH guess failed: "//error%message
      return
   end if

   charges(:) = wfn_ceh%qat(:, 1)
   dpat(:, :) = wfn_ceh%dpat(:, :, 1)
end subroutine ceh_guess_qat

subroutine ceh_guess_qsh(ctx, mol, calc, wfn, accuracy, error, etemp, verbosity)

   !> Calculation context
   type(context_type), intent(inout) :: ctx

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Tight-binding calculator providing the basis and the electric fields
   type(xtb_calculator), intent(in) :: calc

   !> Wavefunction data
   type(wavefunction_type), intent(inout) :: wfn

   !> Accuracy for the CEH calculation
   real(wp), intent(in) :: accuracy

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Electronic temperature of the CEH calculation in hartree, default 4000 K
   real(wp), intent(in), optional :: etemp

   !> Verbosity of the CEH calculation
   integer, intent(in), optional :: verbosity

   real(wp), allocatable :: efield(:), dpat(:, :)

   call get_electric_field(calc, efield)
   allocate(dpat(3, mol%nat))
   call ceh_guess_qat(ctx, mol, wfn%qat(:, 1), dpat, accuracy, error, efield, etemp, &
      & verbosity)
   if (allocated(error)) return

   ! The atomic dipole moments of CEH are not used as guess
   wfn%dpat(:, :, 1) = 0.0_wp
   call shell_partition(mol, calc, wfn)
end subroutine ceh_guess_qsh


!> Sum of the electric fields of a calculator, unallocated without any field
subroutine get_electric_field(calc, efield)

   !> Calculator providing the electric fields
   type(xtb_calculator), intent(in) :: calc

   !> Sum of the electric fields in atomic units
   real(wp), allocatable, intent(out) :: efield(:)

   class(container_type), allocatable :: cont
   integer :: ic

   if (.not.allocated(calc%interactions)) return

   do ic = 1, calc%interactions%get_size()
      call calc%interactions%get_container(ic, cont)
      if (.not.allocated(cont)) cycle
      select type(cont)
      type is(electric_field)
         if (.not.allocated(efield)) allocate(efield(3), source=0.0_wp)
         efield(:) = efield + cont%efield
      end select
   end do
end subroutine get_electric_field


subroutine shell_partition(mol, calc, wfn)
   type(structure_type), intent(in) :: mol
   type(xtb_calculator), intent(in) :: calc
   type(wavefunction_type), intent(inout) :: wfn

   integer :: iat, ii, ish, spin

   call get_occupation(mol, calc%bas, calc%h0, wfn%nocc, wfn%n0at, wfn%n0sh)
   do spin = 1, size(wfn%qat, 2)
      do iat = 1, size(wfn%qat, 1)
         ii = calc%bas%ish_at(iat)
         do ish = 1, calc%bas%nsh_at(iat)
            wfn%qsh(ii+ish, spin) = (wfn%n0sh(ii+ish) / wfn%n0at(iat)) * wfn%qat(iat, spin)
         end do
      end do
   end do
end subroutine shell_partition

end module tblite_wavefunction_guess
