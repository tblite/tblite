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

module test_xtb_external
   use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
   use mctc_env, only : wp
   use mctc_env_testing, only : new_unittest, unittest_type, error_type, check, &
      & test_failed
   use mctc_io, only : structure_type, new
   use mstore, only : get_structure
   use tblite_container, only : container_type, container_cache
   use tblite_context_type, only : context_type
   use tblite_external_field, only : electric_field
   use tblite_external_point_charges, only : point_charges, new_xtb_point_charges
   use tblite_results, only : results_type
   use tblite_wavefunction_type, only : wavefunction_type, new_wavefunction
   use tblite_xtb_calculator, only : xtb_calculator
   use tblite_xtb_gfn1, only : new_gfn1_calculator
   use tblite_xtb_gfn2, only : new_gfn2_calculator
   use tblite_xtb_ipea1, only : new_ipea1_calculator
   use tblite_xtb_singlepoint, only : xtb_singlepoint
   implicit none
   private

   public :: collect_xtb_external

   real(wp), parameter :: acc = 0.0001_wp
   real(wp), parameter :: thr = 100*epsilon(1.0_wp)
   real(wp), parameter :: thr1 = 1e+5*epsilon(1.0_wp)
   real(wp), parameter :: thr2 = sqrt(epsilon(1.0_wp))
   real(wp), parameter :: kt = 300.0_wp * 3.166808578545117e-06_wp

  real(wp), parameter :: aatoau = 1.0_wp / 0.529177249_wp, &
     & ctoau = 1.0_wp / 1.60217653e-19_wp, jtoau = 1.0_wp / 4.3597441775e-18_wp
  !> Convert V/Å = J/(C·Å) to atomic units
  real(wp), parameter :: vatoau = jtoau / (ctoau * aatoau)

  type, extends(container_type) :: empty_interaction
  end type empty_interaction

contains


!> Collect all exported unit tests
subroutine collect_xtb_external(testsuite)

   !> Collection of tests
   type(unittest_type), allocatable, intent(out) :: testsuite(:)

   testsuite = [ &
      new_unittest("gfn1-efield", test_e_mb01), &
      new_unittest("gfn2-efield", test_e_mb02), &
      new_unittest("gfn1-dipole", test_d_mb03), &
      new_unittest("gfn2-dipole", test_d_mb04), &
      new_unittest("gfn1-empty", test_g_mb05), &
      new_unittest("gfn2-empty", test_g_mb06), &
      new_unittest("gfn1-efield-numgrad-il144b", test_g_efield_il144b), &
      new_unittest("gfn2-efield-numgrad-mb08", test_g_efield_mb08), &
      new_unittest("pop-empty", test_pop_empty), &
      new_unittest("gfn1-point-charges-mb01", test_e_pc_mb01), &
      new_unittest("gfn2-point-charges-mb02", test_e_pc_mb02), &
      new_unittest("gfn1-point-charges-numgrad-mb03", test_g_pc_mb03), &
      new_unittest("gfn2-point-charges-numgrad-mb04", test_g_pc_mb04), &
      new_unittest("ipea1-point-charges-numgrad-mb05", test_g_pc_mb05), &
      new_unittest("ipea1-point-charges-coincident-mb06", test_g_pc_mb06) &
      ]

end subroutine collect_xtb_external


subroutine test_e_mb01(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(context_type) :: ctx
   type(structure_type) :: mol
   type(xtb_calculator) :: calc
   type(wavefunction_type) :: wfn
   class(container_type), allocatable :: cont
   real(wp) :: energy
   real(wp), parameter :: ref1 = -33.092759826817499_wp, ref0 = -33.040345115781605_wp

   call get_structure(mol, "MB16-43", "01")
   energy = 0.0_wp

   call new_gfn1_calculator(calc, mol, error)
   if (allocated(error)) return
   call new_wavefunction(wfn, mol%nat, calc%bas%nsh, calc%bas%nao, 1, kt)

   cont = electric_field([-2.0_wp, 0.0_wp, 0.0_wp]*vatoau)
   call calc%push_back(cont)

   call xtb_singlepoint(ctx, mol, calc, wfn, acc, energy, verbosity=0)

   call check(error, energy, ref1, thr=thr1*10)
   if (allocated(error)) return

   call calc%pop(cont)
   call xtb_singlepoint(ctx, mol, calc, wfn, acc, energy, verbosity=0)

   call check(error, energy, ref0, thr=thr1)

end subroutine test_e_mb01


subroutine test_e_mb02(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(context_type) :: ctx
   type(structure_type) :: mol
   type(xtb_calculator) :: calc
   type(wavefunction_type) :: wfn
   class(container_type), allocatable :: cont
   real(wp) :: energy
   real(wp), allocatable :: gradient(:, :), sigma(:, :)
   real(wp), parameter :: ref1 = -24.157134025160921_wp, ref0 = -24.069929678894123_wp

   call get_structure(mol, "MB16-43", "02")
   allocate(gradient(3, mol%nat), sigma(3, 3))
   energy = 0.0_wp

   call new_gfn2_calculator(calc, mol, error)
   if (allocated(error)) return
   call new_wavefunction(wfn, mol%nat, calc%bas%nsh, calc%bas%nao, 1, kt)

   cont = electric_field([0.0_wp, sqrt(2.0_wp), -sqrt(2.0_wp)]*vatoau)
   call calc%push_back(cont)

   call xtb_singlepoint(ctx, mol, calc, wfn, acc, energy, gradient, sigma, verbosity=0)

   call check(error, energy, ref1, thr=thr2)
   if (allocated(error)) return

   call calc%pop(cont)
   call xtb_singlepoint(ctx, mol, calc, wfn, acc, energy, gradient, sigma, verbosity=0)

   call check(error, energy, ref0, thr=thr2)

end subroutine test_e_mb02


subroutine test_d_mb03(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(context_type) :: ctx
   type(structure_type) :: mol
   type(xtb_calculator) :: calc
   type(wavefunction_type) :: wfn, wfn0
   class(container_type), allocatable :: cont
   real(wp), parameter :: step = 1.0e-5_wp
   real(wp) :: energy, efield(3), er, el, numdip(3), dipole(3)
   integer :: i

   call get_structure(mol, "MB16-43", "03")
   energy = 0.0_wp
   efield(:) = 0.0_wp

   call new_gfn1_calculator(calc, mol, error)
   if (allocated(error)) return
   call new_wavefunction(wfn0, mol%nat, calc%bas%nsh, calc%bas%nao, 1, kt)

   cont = electric_field(efield)
   call calc%push_back(cont)

   call xtb_singlepoint(ctx, mol, calc, wfn0, acc, energy, verbosity=0)
   dipole(:) = matmul(mol%xyz, wfn0%qat(:, 1)) + sum(wfn0%dpat(:, :, 1), 2)

   do i = 1, 3
      wfn = wfn0
      efield(i) = efield(i) + step
      call calc%pop(cont)
      cont = electric_field(efield)
      call calc%push_back(cont)
      call xtb_singlepoint(ctx, mol, calc, wfn, acc, er, verbosity=0)

      wfn = wfn0
      efield(i) = efield(i) - 2*step
      call calc%pop(cont)
      cont = electric_field(efield)
      call calc%push_back(cont)
      call xtb_singlepoint(ctx, mol, calc, wfn, acc, el, verbosity=0)

      efield(i) = efield(i) + step
      numdip(i) = -0.5_wp * (er - el) / step
   end do

   if (any(abs(dipole - numdip) > thr2*10)) then
      call test_failed(error, "Numerical dipole moment does not match")
      print "(3es21.14)", dipole
      print '("---")'
      print "(3es21.14)", numdip
      print '("---")'
      print "(3es21.14)", dipole - numdip
   end if

end subroutine test_d_mb03


subroutine test_d_mb04(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(context_type) :: ctx
   type(structure_type) :: mol
   type(xtb_calculator) :: calc
   type(wavefunction_type) :: wfn, wfn0
   class(container_type), allocatable :: cont
   real(wp), parameter :: step = 1.0e-5_wp
   real(wp) :: energy, efield(3), er, el, numdip(3), dipole(3)
   integer :: i

   call get_structure(mol, "MB16-43", "04")
   energy = 0.0_wp
   efield(:) = 0.0_wp

   call new_gfn2_calculator(calc, mol, error)
   if (allocated(error)) return
   call new_wavefunction(wfn0, mol%nat, calc%bas%nsh, calc%bas%nao, 1, kt)

   cont = electric_field(efield)
   call calc%push_back(cont)

   call xtb_singlepoint(ctx, mol, calc, wfn0, acc, energy, verbosity=0)
   dipole(:) = matmul(mol%xyz, wfn0%qat(:, 1)) + sum(wfn0%dpat(:, :, 1), 2)

   do i = 1, 3
      wfn = wfn0
      efield(i) = efield(i) + step
      call calc%pop(cont)
      cont = electric_field(efield)
      call calc%push_back(cont)
      call xtb_singlepoint(ctx, mol, calc, wfn, acc, er, verbosity=0)

      wfn = wfn0
      efield(i) = efield(i) - 2*step
      call calc%pop(cont)
      cont = electric_field(efield)
      call calc%push_back(cont)
      call xtb_singlepoint(ctx, mol, calc, wfn, acc, el, verbosity=0)

      efield(i) = efield(i) + step
      numdip(i) = -0.5_wp * (er - el) / step
   end do

   if (any(abs(dipole - numdip) > thr2*10)) then
      call test_failed(error, "Numerical dipole moment does not match")
      print "(3es21.14)", dipole
      print '("---")'
      print "(3es21.14)", numdip
      print '("---")'
      print "(3es21.14)", dipole - numdip
   end if

end subroutine test_d_mb04


subroutine test_g_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(context_type) :: ctx
   type(structure_type) :: mol
   type(xtb_calculator) :: calc
   type(wavefunction_type) :: wfn
   class(container_type), allocatable :: cont
   real(wp) :: energy
   real(wp), allocatable :: gradient(:, :), sigma(:, :)
   real(wp), parameter :: eref = -27.735987624622005_wp, gref(3, 16) = reshape([&
      & -1.82353787492949E-3_wp,  1.31818459922823E-3_wp,  8.58226495653576E-3_wp, &
      &  1.97688739182230E-2_wp, -7.29458073763057E-3_wp, -6.04380003974638E-3_wp, &
      &  3.98810014714115E-3_wp,  6.14906826920453E-3_wp,  4.80384729197490E-3_wp, &
      &  9.11662446246199E-3_wp,  8.11888967395009E-4_wp, -2.06033497236509E-3_wp, &
      &  6.93297807104095E-3_wp, -9.99636455500038E-4_wp, -5.74433211393415E-3_wp, &
      & -4.86754354610952E-3_wp, -3.06270172653747E-3_wp, -2.01091116475248E-3_wp, &
      &  4.16440905040429E-3_wp, -2.03405181467356E-3_wp, -6.07808932105647E-4_wp, &
      & -2.20381696875807E-2_wp, -1.11474305059426E-4_wp,  7.88311942639446E-3_wp, &
      & -1.13525078678607E-3_wp, -9.03126254289776E-3_wp,  5.41440972040784E-3_wp, &
      & -4.31763236474853E-4_wp,  7.28641048680264E-3_wp,  1.46388718395281E-3_wp, &
      & -9.52395151098753E-3_wp, -3.06196332824414E-4_wp, -1.18009384848677E-2_wp, &
      & -3.17217740137865E-3_wp,  1.23412949417049E-2_wp, -6.93057638998609E-3_wp, &
      &  3.84703556856836E-3_wp, -5.30965159378415E-3_wp, -4.76649943206558E-3_wp, &
      &  4.01813275719477E-3_wp, -6.60996461366484E-3_wp, -4.94608420633252E-3_wp, &
      &  4.66628771990608E-3_wp,  2.54601905375790E-3_wp,  1.53173370986307E-3_wp, &
      & -1.35100476506938E-2_wp,  4.30665380447907E-3_wp,  1.52320234470266E-2_wp],&
      & shape(gref))

   call get_structure(mol, "MB16-43", "05")
   allocate(gradient(3, mol%nat), sigma(3, 3))
   energy = 0.0_wp
   gradient(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp

   call new_gfn2_calculator(calc, mol, error)
   if (allocated(error)) return
   call new_wavefunction(wfn, mol%nat, calc%bas%nsh, calc%bas%nao, 1, kt)

   cont = empty_interaction()
   call calc%push_back(cont)

   call xtb_singlepoint(ctx, mol, calc, wfn, acc, energy, gradient, sigma, verbosity=0)

   call check(error, energy, eref, thr=thr2)
   if (allocated(error)) return
   call check(error, all(abs(gradient - gref) < thr2*10))

end subroutine test_g_mb05


subroutine test_g_mb06(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(context_type) :: ctx
   type(structure_type) :: mol
   type(xtb_calculator) :: calc
   type(wavefunction_type) :: wfn
   class(container_type), allocatable :: cont
   real(wp) :: energy
   real(wp), allocatable :: gradient(:, :), sigma(:, :)
   real(wp), parameter :: eref = -18.559531670207463_wp, gref(3, 16) = reshape([&
      & -7.68855208823154E-3_wp,  2.10638867503445E-2_wp,  2.41215155941334E-3_wp, &
      &  2.90805965762717E-3_wp, -1.75018015056621E-3_wp,  3.85582760443651E-3_wp, &
      &  1.54219205661951E-3_wp,  1.32376377402360E-3_wp,  1.01824888645767E-3_wp, &
      & -1.91452656544107E-2_wp, -2.23384392341465E-2_wp,  5.48586109290690E-3_wp, &
      & -4.39746104836314E-3_wp, -1.10529660508857E-2_wp, -2.03434329217776E-2_wp, &
      &  9.62864183290068E-3_wp,  9.33495782979855E-3_wp,  4.28513096166196E-3_wp, &
      &  3.40301832758327E-3_wp,  1.33326298386767E-2_wp,  3.81296500108361E-4_wp, &
      & -2.32159630655584E-3_wp,  8.79100677206436E-4_wp, -2.03120821307283E-3_wp, &
      &  1.73423639495923E-2_wp,  1.52735549282184E-2_wp, -5.01999960210040E-3_wp, &
      & -3.35073564349097E-3_wp, -1.59744035347341E-2_wp,  8.31528670874199E-3_wp, &
      & -1.82578281101229E-3_wp, -3.86682679585475E-3_wp, -1.47462197318047E-3_wp, &
      &  1.33591887148489E-3_wp, -9.88764121832669E-4_wp,  6.43834617770471E-3_wp, &
      & -2.84651079600129E-3_wp,  1.62990353769770E-3_wp,  1.10448375328198E-3_wp, &
      &  4.00339318812389E-3_wp, -1.03144794325501E-3_wp,  4.05047193028005E-3_wp, &
      &  1.72567953487094E-3_wp, -6.60586563316507E-3_wp, -3.98074228816423E-3_wp, &
      & -3.13363070736831E-4_wp,  7.71096128474042E-4_wp, -4.49710017669782E-3_wp],&
      & shape(gref))

   call get_structure(mol, "MB16-43", "06")
   allocate(gradient(3, mol%nat), sigma(3, 3))
   energy = 0.0_wp
   gradient(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp

   call new_gfn2_calculator(calc, mol, error)
   if (allocated(error)) return
   call new_wavefunction(wfn, mol%nat, calc%bas%nsh, calc%bas%nao, 1, kt)

   cont = empty_interaction()
   call calc%push_back(cont)

   call xtb_singlepoint(ctx, mol, calc, wfn, acc, energy, gradient, sigma, verbosity=0)

   call check(error, energy, eref, thr=thr2)
   if (allocated(error)) return
   call check(error, all(abs(gradient - gref) < thr2*10))

end subroutine test_g_mb06


subroutine test_numgrad(mol, calc, error)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Calculator instance
   type(xtb_calculator), intent(in) :: calc

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(context_type) :: ctx
   type(structure_type) :: moli
   type(wavefunction_type) :: wfn, wfni
   class(container_type), allocatable :: cont
   integer :: iat, ic
   real(wp) :: energy, er, el
   real(wp), allocatable :: gradient(:, :), numgrad(:, :), sigma(:, :)
   real(wp), parameter :: step = 1.0e-5_wp

   allocate(gradient(3, mol%nat), numgrad(3, mol%nat), sigma(3, 3))
   energy = 0.0_wp
   gradient(:, :) = 0.0_wp
   numgrad(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp

   call new_wavefunction(wfn, mol%nat, calc%bas%nsh, calc%bas%nao, 1, kt)
   call xtb_singlepoint(ctx, mol, calc, wfn, acc, energy, gradient, sigma, 0)

   do iat = 1, mol%nat
      do ic = 1, 3
         moli = mol
         wfni = wfn
         moli%xyz(ic, iat) = mol%xyz(ic, iat) + step
         call xtb_singlepoint(ctx, moli, calc, wfni, acc, er, verbosity=0)

         moli = mol
         wfni = wfn
         moli%xyz(ic, iat) = mol%xyz(ic, iat) - step
         call xtb_singlepoint(ctx, moli, calc, wfni, acc, el, verbosity=0)

         numgrad(ic, iat) = 0.5_wp*(er - el)/step
      end do
   end do

   if (any(abs(gradient - numgrad) > thr2)) then
      call test_failed(error, "Gradient in electric field does not match (numerical)")
      print"(3es21.14)", gradient
      print'("---")'
      print"(3es21.14)", numgrad
      print'("---")'
      print"(3es21.14)", gradient-numgrad
   end if

end subroutine test_numgrad


subroutine test_g_efield_il144b(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   type(xtb_calculator) :: calc
   class(container_type), allocatable :: cont

   call get_structure(mol, "IL16", "144B")

   call new_gfn1_calculator(calc, mol, error)
   if (allocated(error)) return

   cont = electric_field([-2.0_wp, 1.0_wp, 0.5_wp]*vatoau)
   call calc%push_back(cont)

   call test_numgrad(mol, calc, error)

end subroutine test_g_efield_il144b

subroutine test_g_efield_mb08(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(xtb_calculator) :: calc
   type(structure_type) :: mol
   class(container_type), allocatable :: cont

   call get_structure(mol, "MB16-43", "08")

   call new_gfn2_calculator(calc, mol, error)
   if (allocated(error)) return

   cont = electric_field([0.0_wp, sqrt(2.0_wp), -sqrt(2.0_wp)]*vatoau)
   call calc%push_back(cont)

   call test_numgrad(mol, calc, error)

end subroutine test_g_efield_mb08


!> Removing a container from an empty list returns no container and keeps the
!> list usable
subroutine test_pop_empty(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(xtb_calculator) :: calc
   class(container_type), allocatable :: cont

   cont = empty_interaction(label="first")
   call calc%push_back(cont)

   call calc%pop(cont)
   call check(error, allocated(cont), "Container was not returned")
   if (allocated(error)) return

   call calc%pop(cont)
   call check(error, .not.allocated(cont), "Empty list returned a container")
   if (allocated(error)) return

   call calc%pop(cont, 1)
   call check(error, .not.allocated(cont), "Empty list returned a container by index")
   if (allocated(error)) return

   cont = empty_interaction(label="second")
   call calc%push_back(cont)

   call calc%pop(cont, 1)
   call check(error, allocated(cont), "Container was not returned after refill")
   if (allocated(error)) return

   call check(error, cont%label, "second")
   if (allocated(error)) return

   call calc%pop(cont)
   call check(error, .not.allocated(cont), "Refilled list was not empty")

end subroutine test_pop_empty


!> Charges of the external point charges used in the regression tests
function pc_charges() result(charge)
   !> Charge of every point charge
   real(wp) :: charge(3)

   charge = [0.6_wp, -0.4_wp, 0.3_wp]
end function pc_charges


!> Positions of the external point charges used in the regression tests
function pc_positions() result(xyz)
   !> Position of every point charge
   real(wp) :: xyz(3, 3)

   xyz = reshape([&
      &  6.00_wp,  1.50_wp, -2.00_wp, &
      & -4.50_wp,  5.00_wp,  3.50_wp, &
      &  0.75_wp, -6.25_wp,  4.00_wp], &
      & [3, 3])
end function pc_positions


!> Chemical hardnesses of the external point charges used in the regression tests
function pc_hardness() result(hardness)
   !> Chemical hardness of every point charge
   real(wp) :: hardness(3)

   hardness = [0.47_wp, 0.58_wp, 0.40_wp]
end function pc_hardness


subroutine test_e_pc_mb01(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(context_type) :: ctx
   type(structure_type) :: mol
   type(xtb_calculator) :: calc
   type(wavefunction_type) :: wfn
   type(point_charges) :: pc
   type(results_type) :: res
   class(container_type), allocatable :: cont
   real(wp) :: energy
   real(wp), parameter :: ref(16) = [&
      & -1.18885129774556E-01_wp, -5.65360026275004E-01_wp, -4.74283360955406E+00_wp, &
      & -5.37191217167220E-01_wp, -5.19231594160906E+00_wp, -4.58760613454354E-01_wp, &
      & -5.71221839732545E-01_wp, -4.88607802684574E+00_wp, -3.23274528173243E+00_wp, &
      & -4.17655893729598E-01_wp, -4.49570084920261E-01_wp, -4.27154542055457E+00_wp, &
      & -1.40781704812826E+00_wp, -1.47378234559417E+00_wp, -3.29732093783267E+00_wp, &
      & -1.38676104618836E+00_wp]

   call get_structure(mol, "MB16-43", "01")
   energy = 0.0_wp

   call new_gfn1_calculator(calc, mol, error)
   if (allocated(error)) return
   call new_wavefunction(wfn, mol%nat, calc%bas%nsh, calc%bas%nao, 1, kt)

   call new_xtb_point_charges(pc, mol, calc%bas, calc%coulomb%es2, pc_charges(), &
      & pc_positions(), pc_hardness(), error)
   if (allocated(error)) return
   cont = pc
   call calc%push_back(cont)

   call xtb_singlepoint(ctx, mol, calc, wfn, acc, energy, verbosity=0, results=res)

   if (any(abs(res%energies - ref) > thr2)) then
      call test_failed(error, "Atom-resolved energies do not match")
      print "(3(es21.14,'_wp,'))", res%energies
   end if

end subroutine test_e_pc_mb01


subroutine test_e_pc_mb02(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(context_type) :: ctx
   type(structure_type) :: mol
   type(xtb_calculator) :: calc
   type(wavefunction_type) :: wfn
   type(point_charges) :: pc
   type(results_type) :: res
   class(container_type), allocatable :: cont
   real(wp) :: energy
   real(wp), parameter :: ref(16) = [&
      & -5.37544193719610E-01_wp, -3.38558007502865E+00_wp, -1.15567632513111E+00_wp, &
      & -4.25956290190076E+00_wp, -5.80070524964797E-01_wp, -3.97590301984228E-01_wp, &
      & -5.54861251630668E-01_wp, -4.85645191202833E-01_wp, -1.56239120957453E+00_wp, &
      & -3.95714483896920E-01_wp, -1.21543898405797E+00_wp,  6.22626321917817E-02_wp, &
      & -4.86531273911902E+00_wp, -5.26301739317258E-01_wp, -5.30643283945113E-01_wp, &
      & -3.75719446159908E+00_wp]

   call get_structure(mol, "MB16-43", "02")
   energy = 0.0_wp

   call new_gfn2_calculator(calc, mol, error)
   if (allocated(error)) return
   call new_wavefunction(wfn, mol%nat, calc%bas%nsh, calc%bas%nao, 1, kt)

   call new_xtb_point_charges(pc, mol, calc%bas, calc%coulomb%es2, pc_charges(), &
      & pc_positions(), pc_hardness(), error)
   if (allocated(error)) return
   cont = pc
   call calc%push_back(cont)

   call xtb_singlepoint(ctx, mol, calc, wfn, acc, energy, verbosity=0, results=res)

   if (any(abs(res%energies - ref) > thr2)) then
      call test_failed(error, "Atom-resolved energies do not match")
      print "(3(es21.14,'_wp,'))", res%energies
   end if

end subroutine test_e_pc_mb02


subroutine test_g_pc_mb03(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   type(xtb_calculator) :: calc

   call get_structure(mol, "MB16-43", "03")

   call new_gfn1_calculator(calc, mol, error)
   if (allocated(error)) return

   call test_numgrad_pc(mol, calc, pc_positions(), error)

end subroutine test_g_pc_mb03


subroutine test_g_pc_mb04(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   type(xtb_calculator) :: calc

   call get_structure(mol, "MB16-43", "04")

   call new_gfn2_calculator(calc, mol, error)
   if (allocated(error)) return

   call test_numgrad_pc(mol, calc, pc_positions(), error)

end subroutine test_g_pc_mb04


subroutine test_g_pc_mb05(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   type(xtb_calculator) :: calc

   call get_structure(mol, "MB16-43", "05")

   call new_ipea1_calculator(calc, mol, error)
   if (allocated(error)) return

   call test_numgrad_pc(mol, calc, pc_positions(), error)

end subroutine test_g_pc_mb05


!> A point charge on top of an atom has a finite energy, the cusp of the
!> Mataga-Nishimoto kernel of IPEA1-xTB must not produce infinite derivatives
subroutine test_g_pc_mb06(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(context_type) :: ctx
   type(structure_type) :: mol
   type(xtb_calculator) :: calc
   type(wavefunction_type) :: wfn
   type(results_type) :: res
   real(wp) :: energy, xyz(3, 3)
   real(wp), allocatable :: gradient(:, :), sigma(:, :)

   call get_structure(mol, "MB16-43", "06")

   call new_ipea1_calculator(calc, mol, error)
   if (allocated(error)) return
   call new_wavefunction(wfn, mol%nat, calc%bas%nsh, calc%bas%nao, 1, kt)

   xyz = pc_positions()
   xyz(:, 1) = mol%xyz(:, 1)

   allocate(gradient(3, mol%nat), sigma(3, 3))
   call push_point_charges(calc, mol, xyz, error)
   if (allocated(error)) return
   call xtb_singlepoint(ctx, mol, calc, wfn, acc, energy, gradient, sigma, 0, results=res)

   call check(error, ieee_is_finite(energy), "Energy is not finite")
   if (allocated(error)) return

   call check(error, all(ieee_is_finite(gradient)), "Molecular gradient is not finite")
   if (allocated(error)) return

   call check(error, all(ieee_is_finite(res%point_charge_gradient)), &
      & "Point-charge gradient is not finite")

end subroutine test_g_pc_mb06


!> Compare the analytic derivatives of the point-charge interaction with their
!> numerical counterparts, for the atoms as well as for the point charges
subroutine test_numgrad_pc(mol, calc, pcxyz, error)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Calculator instance
   type(xtb_calculator), intent(inout) :: calc

   !> Positions of the external point charges
   real(wp), intent(in) :: pcxyz(:, :)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(context_type) :: ctx
   type(structure_type) :: moli
   type(wavefunction_type) :: wfn
   type(results_type) :: res
   integer :: iat, ic, ipc, npc
   real(wp) :: energy, er, el
   real(wp), allocatable :: gradient(:, :), numgrad(:, :)
   real(wp), allocatable :: pcgrad(:, :), numpcgrad(:, :), xyz(:, :), sigma(:, :)
   real(wp), parameter :: step = 1.0e-5_wp

   npc = size(pcxyz, 2)
   allocate(gradient(3, mol%nat), numgrad(3, mol%nat), sigma(3, 3))
   allocate(numpcgrad(3, npc), source=0.0_wp)
   energy = 0.0_wp
   gradient(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp

   call new_wavefunction(wfn, mol%nat, calc%bas%nsh, calc%bas%nao, 1, kt)

   call push_point_charges(calc, mol, pcxyz, error)
   if (allocated(error)) return
   call xtb_singlepoint(ctx, mol, calc, wfn, acc, energy, gradient, sigma, 0, results=res)
   call pop_point_charges(calc)

   if (.not.allocated(res%point_charge_gradient)) then
      call test_failed(error, "Point-charge gradient is not available")
      return
   end if
   pcgrad = res%point_charge_gradient

   do iat = 1, mol%nat
      do ic = 1, 3
         moli = mol
         moli%xyz(ic, iat) = mol%xyz(ic, iat) + step
         call energy_point_charges(ctx, moli, calc, wfn, pcxyz, er, error)
         if (allocated(error)) return

         moli = mol
         moli%xyz(ic, iat) = mol%xyz(ic, iat) - step
         call energy_point_charges(ctx, moli, calc, wfn, pcxyz, el, error)
         if (allocated(error)) return

         numgrad(ic, iat) = 0.5_wp*(er - el)/step
      end do
   end do

   if (any(abs(gradient - numgrad) > thr2)) then
      call test_failed(error, "Molecular gradient does not match (numerical)")
      return
   end if

   do ipc = 1, npc
      do ic = 1, 3
         xyz = pcxyz
         xyz(ic, ipc) = pcxyz(ic, ipc) + step
         call energy_point_charges(ctx, mol, calc, wfn, xyz, er, error)
         if (allocated(error)) return

         xyz = pcxyz
         xyz(ic, ipc) = pcxyz(ic, ipc) - step
         call energy_point_charges(ctx, mol, calc, wfn, xyz, el, error)
         if (allocated(error)) return

         numpcgrad(ic, ipc) = 0.5_wp*(er - el)/step
      end do
   end do

   if (any(abs(pcgrad - numpcgrad) > thr2)) then
      call test_failed(error, "Point-charge gradient does not match (numerical)")
      print"(3es21.14)", pcgrad
      print'("---")'
      print"(3es21.14)", numpcgrad
      print'("---")'
      print"(3es21.14)", pcgrad-numpcgrad
   end if

end subroutine test_numgrad_pc


!> Evaluate the energy in the field of a set of external point charges
subroutine energy_point_charges(ctx, mol, calc, wfn, pcxyz, energy, error)

   !> Calculation context
   type(context_type), intent(inout) :: ctx

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Calculator instance
   type(xtb_calculator), intent(inout) :: calc

   !> Wavefunction data used as starting point
   type(wavefunction_type), intent(in) :: wfn

   !> Positions of the external point charges
   real(wp), intent(in) :: pcxyz(:, :)

   !> Total energy
   real(wp), intent(out) :: energy

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(wavefunction_type) :: wfni

   wfni = wfn
   call push_point_charges(calc, mol, pcxyz, error)
   if (allocated(error)) return
   call xtb_singlepoint(ctx, mol, calc, wfni, acc, energy, verbosity=0)
   call pop_point_charges(calc)

end subroutine energy_point_charges


!> Add the point-charge container used in the gradient tests to the calculator
subroutine push_point_charges(calc, mol, pcxyz, error)

   !> Calculator instance
   type(xtb_calculator), intent(inout) :: calc

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Positions of the external point charges
   real(wp), intent(in) :: pcxyz(:, :)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(point_charges) :: pc
   class(container_type), allocatable :: cont

   call new_xtb_point_charges(pc, mol, calc%bas, calc%coulomb%es2, pc_charges(), &
      & pcxyz, pc_hardness(), error)
   if (allocated(error)) return

   cont = pc
   call calc%push_back(cont)

end subroutine push_point_charges


!> Remove the point-charge container again
subroutine pop_point_charges(calc)

   !> Calculator instance
   type(xtb_calculator), intent(inout) :: calc

   class(container_type), allocatable :: cont

   call calc%pop(cont)

end subroutine pop_point_charges


end module test_xtb_external
