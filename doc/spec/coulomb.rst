.. _coulomb:

Electrostatic interactions
==========================

.. contents::


Second order
------------


Isotropic electrostatics
~~~~~~~~~~~~~~~~~~~~~~~~

The isotropic electrostatic in a shell-resolved formulation is given by the parametrized Coulomb interaction between shellwise partial charges

.. math::

   E_\text{IES} =
   \frac12 \sum_{\text{A},\text{B}} \sum_{l,l'}^{s,p,d}
   q^{l}_\text{A} \gamma^{ll'}_\text{AB} q^{l'}_\text{B}

The interaction potential is parametrized by a Klopman–Ohno type potential in the xTB Hamiltonian or the γ-functional as used in the DFTB Hamiltonian.

Klopman–Ohno kernel
^^^^^^^^^^^^^^^^^^^

The interaction kernel for the Klopman–Ohno electrostatic is given by

.. math::

   \gamma^{ll'}_\text{AB} =
   \left(
   R_\text{AB}^g + f_\text{av}(\eta_A^l, \eta_B^{l'})^{-g}
   \right)^{-\frac1g}

where η:sub:`A/B` are the chemical hardness parameters of the respective shells and *g* is the exponent to manipulate the potential shape.

For three-dimensional periodic systems the kernel is evaluated using a generalized Ewald partition.\ :footcite:`buccheri2025`
With :math:`a=\eta_{Al,Bl'}^{-1}` (the inverse averaged hardness), the kernel is expanded in inverse powers of the distance

.. math::

   \gamma(r) = \sum_{n=1}^{N} c_n r^{-n} + \rho(r),

where the leading terms are lattice-summed with Ewald's method and the residual :math:`\rho` is summed in real space up to 40 bohr.

- :math:`g=2` (Klopman–Ohno): :math:`c_{2j+1}=\binom{-1/2}{j}a^{2j}` for :math:`j\le4`, so :math:`N=9` and :math:`\rho=(r^2+a^2)^{-1/2}-\sum_j c_{2j+1}r^{-2j-1}` decays as :math:`r^{-11}`.
- :math:`g=1` (Mataga–Nishimoto): :math:`c_n=(-a)^{n-1}` for :math:`n\le10`, and :math:`\rho=a^{10}/[r^{10}(r+a)]`.
- Other values of :math:`g` are rejected for periodic systems.

For a lattice translation :math:`\mathbf T`, :math:`r_{\mathbf T}=\lvert\mathbf R+\mathbf T\rvert`, :math:`x=\alpha^2r_{\mathbf T}^2`, :math:`y=G^2/(4\alpha^2)` and :math:`\Gamma_n=\Gamma(n/2)`, the generalized lattice sums are

.. math::

   \begin{split}
   S_n(\mathbf R) ={}&
   \sum_{\mathbf T}^{\prime}
   \frac{\Gamma(n/2, x)}{\Gamma_n\,r_{\mathbf T}^n}
   +\frac{\pi^{3/2}}{V\Gamma_n}\sum_{\mathbf G\ne0}
   \left(\frac G2\right)^{n-3}\Gamma\!\left(\frac{3-n}{2}, y\right)
   \cos(\mathbf G\cdot\mathbf R) \\
   &+K_n
   -\delta_{\mathbf R,0}\frac{2\alpha^n}{n\Gamma_n},
   \end{split}

where the prime excludes :math:`r_{\mathbf T}=0` and :math:`V` is the unit-cell volume.
The :math:`\mathbf G=0` contribution is

.. math::

   K_n = \frac{2\pi^{3/2}\alpha^{n-3}}{V\Gamma_n(n-3)}\quad(n\ne3),
   \qquad
   K_3 = \frac{4\pi}{V}\left[
   \ln\!\left(\frac{\alpha}{\sqrt\pi}\right)
   +\frac12\left(\ln\pi-\psi\!\left(\frac32\right)\right)
   \right],

with the digamma function :math:`\psi`.
It makes every :math:`S_n` independent of :math:`\alpha`.
For :math:`n=1` it is the neutralizing background :math:`K_1=-\pi/(V\alpha^2)`, which gives the energy of charged cells in a uniform compensating background.
For :math:`g=1`, the lattice sums of the :math:`r^{-2}` and :math:`r^{-3}` terms diverge unless :math:`\sum_t q_t a_{st}` vanishes; the Ewald result is their background-regularized value.


γ-functional kernel
^^^^^^^^^^^^^^^^^^^

The interaction kernel for the DFTB γ-functional is derived from the integral of two exponential densities

.. math::

   \begin{split}
   \gamma^{ll'}_\text{AB} =
   \frac1{R_\text{AB}}
   - \exp[-\tau_\text{A}R]
     \left(
     \frac{\tau_\text{B}^4\tau_\text{A}}{2(\tau_\text{A}^2-\tau_\text{B}^2)^2}
     - \frac{\tau_\text{B}^6\tau_\text{A} - 3\tau_\text{B}^4\tau_\text{A}^2}
       {(\tau_\text{A}^2-\tau_\text{B}^2)^3 R_\text{AB}}
     \right)
     \\
   - \exp[-\tau_\text{B}R]
     \left(
     \frac{\tau_\text{A}^4\tau_\text{B}}{2(\tau_\text{B}^2-\tau_\text{A}^2)^2}
     - \frac{\tau_\text{A}^6\tau_\text{B} - 3\tau_\text{A}^4\tau_\text{B}^2}
       {(\tau_\text{B}^2-\tau_\text{A}^2)^3 R_\text{AB}}
     \right)
   \end{split}

where τ:sub:`A/B` are scaled Hubbard parameters of the respective shells and *R* is the distance between the atomic sides.

For three-dimensional periodic systems, :math:`1/R` is lattice-summed with Ewald's method including the neutralizing background :math:`-\pi/(V\alpha^2)`, and the exponential short-range part is summed in real space until it drops below machine precision.


Anisotropic electrostatics
~~~~~~~~~~~~~~~~~~~~~~~~~~

The anisotropic electrostatic in an atom-resolved formulation is given by the multipole interactions between the different moments:

.. math::

   E_\text{AES} =
   \sum_{\text{A},\text{B}} \sum_{k}^{x,y,z}
   q_\text{A} \gamma^{k}_\text{AB} \mu^{k}_\text{B}
   + \frac12 \sum_{\text{A},\text{B}} \sum_{k,k'}^{x,y,z}
   \mu^{k}_\text{A} \gamma^{kk'}_\text{AB} \mu^{k'}_\text{B}
   + \sum_{\text{A},\text{B}} \sum_{k,k'}^{x,y,z}
   q_\text{A} \gamma^{kk'}_\text{AB} \theta^{kk'}_\text{B}


Third order
-----------

The isotropic third-order contributions are included as the trace of the on-site shell-resolved Hubbard derivatives.

.. math::

   E_\text{IXC} =
   \frac13 \sum_\text{A} \sum_{l}
   \Gamma^l_\text{A} (q^l_\text{A})^3


Literature
----------

.. footbibliography::