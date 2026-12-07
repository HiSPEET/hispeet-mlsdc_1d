!------------------------------------------------------------------------------!
! This file is part of HiSPEET: High-order Spectral Element Techniques         !
!                                                                              !
! Copyright (C) 2026 by the HiSPEET authors and the                            !
! Chair of Fluid Mechanics, TU Dresden, 01062 Dresden, Germany                 !
!                                                                              !
! HiSPEET is free software: you can redistribute it and/or modify              !
! it under the terms of the GNU General Public License as published by         !
! the Free Software Foundation, either version 3 of the License, or            !
! (at your option) any later version.                                          !
!                                                                              !
! HiSPEET is distributed in the hope that it will be useful,                   !
! but WITHOUT ANY WARRANTY; without even the implied warranty of               !
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.                         !
! See the GNU General Public License for more details.                         !
!                                                                              !
! You should have received a copy of the GNU General Public License            !
! along with HiSPEET. If not, see <http://www.gnu.org/licenses/>.              !
!------------------------------------------------------------------------------!

!> summary:  Base class for compressible Navier-Stokes problems
!> author:   Joerg Stiller, Benedikt Wex
!> date:     2023/11/03
!===============================================================================

module CL__Problem__CNS__1D

  use, intrinsic :: IEEE_Arithmetic

  use Kind_Parameters, only: RNP
  use Constants
  use Execution_Control
  use Logging_Levels
  use CL__Problem__1D
  use CL__Operator__1D

  implicit none
  private

  public :: CL_Problem_CNS_1D
  public :: CL_Problem_CNS_Options_1D

  !-----------------------------------------------------------------------------
  !> Type for defining and handling 1D compressible Navier-Stokes problems
  !>
  !> TBD

  type, abstract, extends(CL_Problem_1D) :: CL_Problem_CNS_1D

    real(RNP) :: r_gas    !< specific gas constant
    real(RNP) :: gamma    !< ratio of specific heats
    real(RNP) :: c_v      !< specific heat at constant volume
    real(RNP) :: c_p      !< specific heat at constant pressure
    real(RNP) :: eta      !< dynamic viscosity
    real(RNP) :: prandtl  !< Prandtl number
    real(RNP) :: lambda   !< thermal conductivity

    integer   :: n_krylov !< dimension of GMRES Krylov subspaces
    integer   :: precon   !< preconditioning method

  contains

    procedure :: HasDiffusion
    procedure :: ConvectiveFlux
    procedure :: ConvectiveJacobian
    procedure :: ConvectiveEigensystem
    procedure :: GetConvectionTerm
    procedure :: GetHybridDiffusionTerm
    procedure :: GetDiffusionTerm
    procedure :: GetSDTerm
    procedure :: DiffusionSolver
    procedure :: GetMaxVelocity
    procedure :: GetMaxDiffusivity
    procedure :: RegularityFilter

    ! CNS specific procedures ..................................................

    ! initialization
    procedure :: Init_CL_Problem_CNS_1D

    ! transformations
    procedure :: ConservativeToPrimitive
    procedure :: PrimitiveToConservative
    procedure :: ConservativeToCharacteristic
    procedure :: CharacteristicToConservative

    ! convection
    procedure :: NumericalConvectiveFlux

  end type CL_Problem_CNS_1D

  !-----------------------------------------------------------------------------
  !> Compressible Navier-Stokes options

  type, extends(CL_Problem_Options_1D) :: CL_Problem_CNS_Options_1D

    ! fluid properties
    real(RNP) :: r_gas   = 287.280E+0_RNP !< specific gas constant
    real(RNP) :: gamma   =   1.400E+0_RNP !< ratio of specific heats
    real(RNP) :: eta     =   1.800E-5_RNP !< dynamic viscosity
    real(RNP) :: prandtl =   0.750E+0_RNP !< Prandtl number

    ! solver options
    integer :: n_krylov = 1       !< dimension of GMRES Krylov subspaces
    integer :: precon   = 0       !< preconditioning method
                                  !!   - `0` none
                                  !!   - `1` Schwarz using diagonal diffusivity
                                  !!   - `2` Schwarz using PD diagonalization
                                  !!   - `3` Schwarz using SD diagonalization

  end type CL_Problem_CNS_Options_1D

  !=============================================================================
  ! Procedures defined in submodules

  interface

    !---------------------------------------------------------------------------
    !> Unified CNS diffusion term combining physical and streamline contributions

    module subroutine GetHybridDiffusionTerm &
        (this, cl_operator, comp, theta, bv, u_0, u, r_d)

      class(CL_Problem_CNS_1D), intent(in)  :: this
      class(CL_Operator_1D),    intent(in)  :: cl_operator !< spatial operators
      character(len=*),         intent(in)  :: comp        !< composition flag
      real(RNP),                intent(in)  :: theta       !< SD time scale
      real(RNP), optional,      intent(in)  :: bv(:,:)     !< boundary values
      real(RNP), contiguous,    intent(in)  :: u_0(0:,:,:) !< u₀(x,t)
      real(RNP), contiguous,    intent(in)  :: u  (0:,:,:) !< u(x,t)
      real(RNP), contiguous,    intent(out) :: r_d(0:,:,:) !< diffusion RHS

    end subroutine GetHybridDiffusionTerm

    !---------------------------------------------------------------------------
    !> Implicit CNS diffusion solver

    module subroutine DiffusionSolver( this, cl_operator, dt, theta, bv, f &
                                     , u_0, u, method, i_max, r_red, r_max )

      class(CL_Problem_CNS_1D), intent(in)    :: this
      class(CL_Operator_1D),    intent(in)    :: cl_operator
      real(RNP),                intent(in)    :: dt          !< ∆t = t - t₀
      real(RNP),                intent(in)    :: theta       !< SD time scale θ
      real(RNP),                intent(in)    :: bv (:,:)    !< boundary values
      real(RNP), contiguous,    intent(in)    :: f  (0:,:,:) !< sources
      real(RNP), contiguous,    intent(in)    :: u_0(0:,:,:) !< frozen solution
      real(RNP), contiguous,    intent(inout) :: u  (0:,:,:) !< approx solution
      integer,                  intent(in)    :: method      !< solution method
      integer,                  intent(in)    :: i_max       !< max num iterations
      real(RNP), optional,      intent(in)    :: r_red       !< residual reduction
      real(RNP), optional,      intent(in)    :: r_max       !< max residual

    end subroutine DiffusionSolver

  end interface

  !=============================================================================

contains

  !-----------------------------------------------------------------------------
  !> Initialization of the base type

  subroutine Init_CL_Problem_CNS_1D(this, opt)
    class(CL_Problem_CNS_1D),         intent(inout) :: this
    class(CL_Problem_CNS_Options_1D), intent(in)    :: opt

    call this % Init_CL_Problem_1D(opt)

    this % nc = 3

    this % r_gas    = opt % r_gas
    this % gamma    = opt % gamma
    this % eta      = opt % eta
    this % prandtl  = opt % prandtl
    this % n_krylov = opt % n_krylov
    this % precon   = opt % precon

    this % c_v      = this % r_gas / (this % gamma - 1)
    this % c_p      = this % c_v * this % gamma
    this % lambda   = this % c_p * this % eta / this % prandtl

  end subroutine Init_CL_Problem_CNS_1D

  !-----------------------------------------------------------------------------
  !> Query whether problem has non vanishing physical diffusion

  logical function HasDiffusion(this)
    class(CL_Problem_CNS_1D), intent(in) :: this

    HasDiffusion = this % eta > 0 .or. this % dc_diffusivity > 0

  end function HasDiffusion

  !-----------------------------------------------------------------------------
  !> Calculates the convective flux with given conservative variables

  pure function ConvectiveFlux(this, u) result(f_c)
    class(CL_Problem_CNS_1D), intent(in) :: this
    real(RNP), intent(in) :: u(:)
    real(RNP) :: f_c(this%nc)

    real(RNP) ::  v, p

    v = u(2) / u(1)
    p = (this%gamma - 1) * (u(3) - u(2)*u(2) / (2*u(1)))

    f_c(1:3) = v * u(1:3) + [ ZERO, p, v*p ]

  end function ConvectiveFlux

  !-----------------------------------------------------------------------------
  !> Calculates the Jacobian ot the Convective Term

  pure function ConvectiveJacobian(this, u) result(A_c)
    class(CL_Problem_CNS_1D), intent(in) :: this
    real(RNP), intent(in) :: u(:)
    real(RNP) :: A_c(this%nc,this%nc)

    real(RNP) :: v, e_k, h_t

    associate(gamma => this % gamma)

      v   = u(2)/u(1)
      e_k = HALF*v*v
      h_t = gamma*u(3)/u(1) - (gamma-1)*e_k

      A_c(1,1:3) = [ ZERO                    ,  ONE                  , ZERO    ]
      A_c(2,1:3) = [ (gamma-3)*e_k           , -(gamma-3)*v          , gamma-1 ]
      A_c(3,1:3) = [ -v*(h_t - (gamma-1)*e_k),  h_t - 2*(gamma-1)*e_k, gamma*v ]

    end associate

  end function ConvectiveJacobian

  !-----------------------------------------------------------------------------
  !> Calculates the Eigendecomposition of the Convective Jacobian

  pure subroutine ConvectiveEigensystem(this, u, lambda, R, L)
    class(CL_Problem_CNS_1D), intent(in)  :: this
    real(RNP),                intent(in)  :: u(:)
    real(RNP), optional,      intent(out) :: lambda(:)
    real(RNP), optional,      intent(out) :: R(:,:)
    real(RNP), optional,      intent(out) :: L(:,:)

    real(RNP) :: a, aa, ek, h, p, rho, T, v, z2

    associate(gamma => this%gamma)

      v   = u(2)/u(1)
      ek  = HALF * v**2
      rho = u(1)
      p   = (gamma - 1) * (u(3) - HALF*u(2)*v)
      aa  = gamma * (p/rho)
      a   = sqrt(aa)
      T   = p/(u(1)*this%r_gas)
      h   = this%c_p * T

      if(present(lambda)) then
        lambda(1:3) = [v-a , v , v+a ]
      end if

      if(present(R)) then
        R(1,1:3) = [ ONE          , ONE , ONE          ]
        R(2,1:3) = [ v - a        , v   , v + a        ]
        R(3,1:3) = [ h + ek - v*a , ek  , h + ek + v*a ]
      end if

      if(present(L)) then
        z2 = a/(gamma-1)
        L(1,1:3) = [ ek  + v*z2 , -v - z2 ,  ONE ]
        L(2,1:3) = [ 2*h - 2*ek , 2*v     , -TWO ]
        L(3,1:3) = [ ek  - v*z2 , -v + z2 ,  ONE ]
        L = HALF/h * L
      end if

    end associate

  end subroutine ConvectiveEigensystem

  !-----------------------------------------------------------------------------
  !> Convective contribution to RHS of DG-SEM formulation

  subroutine GetConvectionTerm(this, cl_operator, bv, u, r_c)
    class(CL_Problem_CNS_1D), intent(in)  :: this
    class(CL_Operator_1D),    intent(in)  :: cl_operator
    real(RNP),                intent(in)  :: bv (:,:)
    real(RNP), contiguous,    intent(in)  :: u  (0:,:,:)
    real(RNP), contiguous,    intent(out) :: r_c(0:,:,:)

    real(RNP), allocatable :: MD_t(:,:), f_q(:,:), u_q(:,:), h_c(:,:)
    real(RNP), allocatable :: u_l(:,:), u_r(:,:)
    logical :: use_interpolation
    integer :: e, i, j, j0

    associate( eop      => cl_operator % eop      &
             , qop      => cl_operator % qop      &
             , iop      => cl_operator % iop_uq   &
             , po       => cl_operator % eop % po &
             , qo       => cl_operator % qop % po &
             , ne       => cl_operator % ne       &
             , activity => cl_operator % activity )

      ! initialization .........................................................

      allocate(MD_t(0:po, 0:qo), f_q(0:qo,3), u_q(0:qo,3), h_c(0:ne,3))

      use_interpolation = qo /= po

      if (use_interpolation) then
        j0 = lbound(iop%A,1)
        do i = 0, po
        do j = 0, qo
          MD_t(i,j) = qop%w(j) * dot_product(iop%A(j0+j,:), eop%D(:,i))
        end do
        end do
      else
        do i = 0, po
        do j = 0, po
          MD_t(i,j) = eop%w(j) * eop%D(j,i)
        end do
        end do
      end if

      ! element integrals ......................................................

      !$omp do
      do e = 1, ne
        if (activity(e) > 0) then

          ! compute fluxes in quadrature points
          if (use_interpolation) then
            u_q(:,1) = matmul(iop%A, u(:,e,1))
            u_q(:,2) = matmul(iop%A, u(:,e,2))
            u_q(:,3) = matmul(iop%A, u(:,e,3))
          else
            u_q(:,1) = u(:,e,1)
            u_q(:,2) = u(:,e,2)
            u_q(:,3) = u(:,e,3)
          end if

          ! compute flux
          do i = 0, qo
            f_q(i,:) = ConvectiveFlux(this, u_q(i,:))
          end do

          ! apply mass-weighted transposed diff-matrix
          r_c(:,e,1) = matmul(MD_t, f_q(:,1))
          r_c(:,e,2) = matmul(MD_t, f_q(:,2))
          r_c(:,e,3) = matmul(MD_t, f_q(:,3))

        else
          r_c(:,e,:) = 0
        end if
      end do

      ! element boundary fluxes ................................................

      allocate(u_l(0:ne,3), u_r(0:ne,3))

      u_l(1:ne  ,:) = u(po,1:ne,:)
      u_r(0:ne-1,:) = u( 0,1:ne,:)

      ! left boundary
      select case(this % bc(1))
        case('P')
          u_l(0,:) = u(po,ne,:)
        case('S')
          u_l(0,:) = bv(:,1)
        case('D')
          u_l(0,:) = 2*bv(:,1) - u(0,1,:)
        case default
          u_l(0,:) = u(0,1,:)
      end select

      ! right boundary
      select case(this % bc(2))
        case('P')
          u_r(ne,:) = u(0,1,:)
        case('S')
          u_r(ne,:) = bv(:,2)
        case('D')
          u_r(ne,:) = 2*bv(:,2) - u(po,ne,:)
        case default
          u_r(ne,:) = u(po,ne,:)
      end select

      do e = 0, ne
        h_c(e,:) = NumericalConvectiveFlux(this, u_l(e,:), u_r(e,:))
      end do

      !$omp do
      do e = 1, ne
        if (activity(e) > 0) then
          r_c( 0,e,:) = r_c( 0,e,:) + h_c(e-1,:)
          r_c(po,e,:) = r_c(po,e,:) - h_c(e,:)
          if (any(ieee_is_nan(r_c(:,e,:)))) then
            write(*,'(A,I0)') 'NaN in CNS convection term, element ', e
            error stop 'Invalid CNS convection term'
          end if
        end if
      end do

      ! finalization ...........................................................

      deallocate(MD_t, f_q, u_q, h_c, u_l, u_r)

    end associate

  end subroutine GetConvectionTerm

  !-----------------------------------------------------------------------------
  !> Diffusive contribution to RHS of DG-SEM formulation

  subroutine GetDiffusionTerm(this, cl_operator, bv, u, r_d)
    class(CL_Problem_CNS_1D), intent(in)  :: this
    class(CL_Operator_1D),    intent(in)  :: cl_operator
    real(RNP),                intent(in)  :: bv (:,:)    !< boundary values
    real(RNP), contiguous,    intent(in)  :: u  (0:,:,:) !< u(x,t)
    real(RNP), contiguous,    intent(out) :: r_d(0:,:,:) !< diffusion RHS

    real(RNP), parameter :: theta = 0

    call GetHybridDiffusionTerm(this, cl_operator, 'PD', theta, bv, u, u, r_d)

  end subroutine GetDiffusionTerm

  !-----------------------------------------------------------------------------
  !> Streamline-diffusion contribution to RHS of DG-SEM formulation
  !>
  !> Evaluates the weak form of the streamline-diffusion operators for `u`
  !> using `u₀` for computing the streamline diffusivity.

  subroutine GetSDTerm(this, cl_operator, theta, bv, u_0, u, r_sd)
    class(CL_Problem_CNS_1D), intent(in)  :: this
    class(CL_Operator_1D),    intent(in)  :: cl_operator
    real(RNP),                intent(in)  :: theta        !< SD time scale θ
    real(RNP),                intent(in)  :: bv  (:,:)    !< boundary values
    real(RNP), contiguous,    intent(in)  :: u_0 (0:,:,:) !< u₀(x,t)
    real(RNP), contiguous,    intent(in)  :: u   (0:,:,:) !< u(x,t)
    real(RNP), contiguous,    intent(out) :: r_sd(0:,:,:) !< SD-RHS

    character, parameter :: comp = 'S'

    call GetHybridDiffusionTerm( &
        this, cl_operator, comp, theta, bv, u_0, u, r_sd)

  end subroutine GetSDTerm

  !-----------------------------------------------------------------------------
  !> Provides the maximum velocity based on eigenvalues of advective Jacobian

  subroutine GetMaxVelocity(this, cl_operator, u, v_max)
    class(CL_Problem_CNS_1D), intent(in)  :: this
    class(CL_Operator_1D),    intent(in)  :: cl_operator
    real(RNP), contiguous,    intent(in)  :: u(0:,:,:) !< solution variable
    real(RNP),                intent(out) :: v_max     !< maximum velocity

    real(RNP) :: a, v, T
    integer   :: e, i

    v_max = 0

    do e = 1, cl_operator % ne
      if (cl_operator % activity(e) > 0) then
        do i = 0, cl_operator % eop % po
          call ConservativeToPrimitive(this, u(i,e,:), v, T)
          a = sqrt(this%gamma * this%r_gas * T)
          v_max = max(v_max, abs(v) + a)
        end do
      end if
    end do

  end subroutine GetMaxVelocity

  !-----------------------------------------------------------------------------
  !> Provides the maximum diffusivity

  subroutine GetMaxDiffusivity(this, cl_operator, u, nu_max)
    class(CL_Problem_CNS_1D), intent(in)  :: this
    class(CL_Operator_1D),    intent(in)  :: cl_operator
    real(RNP), contiguous,    intent(in)  :: u(0:,:,:)  !< solution variable
    real(RNP),                intent(out) :: nu_max     !< maximum velocity

    real(RNP) :: c_eta
    integer   :: e

    nu_max = 0

    if (this%eta <= 0) return

    c_eta = this%eta * max(4*THIRD, 1/this%prandtl)

    do e = 1, cl_operator % ne
      if (cl_operator % activity(e) > 0) then
        nu_max = max(nu_max, c_eta / minval(u(:,e,1)))
      end if
    end do

  end subroutine GetMaxDiffusivity

  !=============================================================================
  ! CNS specific routines

  !-----------------------------------------------------------------------------
  !> Convert conservative variables into primitive ones

  pure subroutine ConservativeToPrimitive(this, u, v, T, p, s)
    class(CL_Problem_CNS_1D), intent(in)  :: this
    real(RNP),                intent(in)  :: u(:) !< conservative variables u(3)
    real(RNP),  optional,     intent(out) :: v    !< velocity
    real(RNP),  optional,     intent(out) :: T    !< temperature
    real(RNP),  optional,     intent(out) :: p    !< pressure
    real(RNP),  optional,     intent(out) :: s    !< specific entropy

    real(RNP) ::  T_, p_

    p_ = (this%gamma - 1) * (u(3) - u(2)*u(2) / (2*u(1)))
    T_ = p_ / (u(1) * this%r_gas)

    if (present(v)) v = u(2) / u(1)
    if (present(p)) p = p_
    if (present(T)) T = T_
    if (present(s)) s = this%c_p * log(T_) - this%r_gas * log(p_)

  end subroutine ConservativeToPrimitive

  !-----------------------------------------------------------------------------
  !> Converts primitive variables into conservative ones

  pure subroutine PrimitiveToConservative(this, v, T, p, u)
    class(CL_Problem_CNS_1D), intent(in)  :: this
    real(RNP),                intent(in)  :: v
    real(RNP),                intent(in)  :: T
    real(RNP),                intent(in)  :: p
    real(RNP),                intent(out) :: u(:)

    u = p / (this%r_gas*T) * [ONE, v, this%c_v * T + HALF*v*v]

  end subroutine PrimitiveToConservative

  !-----------------------------------------------------------------------------
  !> Converts conservative variables into characteristic ones

  pure subroutine ConservativeToCharacteristic(this, u, z)
    class(CL_Problem_CNS_1D), intent(in)  :: this
    real(RNP),                intent(in)  :: u(:)
    real(RNP),                intent(out) :: z(:)

    real(RNP) :: v, p, T, c

    v    = u(2) / u(1)
    p    = (this%gamma - 1) * (u(3) - HALF*v*u(2))
    T    = p / (this%r_gas * u(1))
    c    = 2 / (this%gamma - 1) * sqrt(this%gamma * this%r_gas * T)

    z(1) = c - v
    z(2) = this%c_p * log(T) - this%r_gas * log(p)
    z(3) = c + v

  end subroutine ConservativeToCharacteristic

  !-----------------------------------------------------------------------------
  !> Converts characteristic variable into conservative ones

  pure subroutine CharacteristicToConservative(this, z, u)
    class(CL_Problem_CNS_1D), intent(in)  :: this
    real(RNP),                intent(in)  :: z(:)
    real(RNP),                intent(out) :: u(:)

    real(RNP) :: v, T, p

    associate(r_gas => this%r_gas, gamma => this%gamma)
      v = (z(3) - z(1)) * HALF
      T = (gamma - 1)**2 / (16 * gamma * r_gas) * (z(1) + z(3))**2
      p = T**(gamma /(gamma - 1)) * exp(-z(2)/r_gas)
      u = p / (r_gas * T) * [ONE, v, this%c_v*T + HALF*v*v]
    end associate

  end subroutine CharacteristicToConservative

  !-----------------------------------------------------------------------------
  !> Calculates the Numerical Roe-Flux without entropy fix

  pure function NumericalConvectiveFlux(this, u_l, u_r) result(h_c)
    class(CL_Problem_CNS_1D), intent(in) :: this
    real(RNP), intent(in) :: u_l(:)
    real(RNP), intent(in) :: u_r(:)
    real(RNP) :: h_c(3)

    real(RNP), dimension(3)   :: delta, lambda, lambda_l, lambda_r, u_roe
    real(RNP), dimension(3,3) :: abs_A, R, L
    integer :: i, j

    ! left and right eigenvalues
    call ConvectiveEigensystem(this, u_l, lambda_l)
    call ConvectiveEigensystem(this, u_r, lambda_r)

    ! Roe average and eigensystem,
    u_roe = RoeAverage(this, u_l, u_r)
    call ConvectiveEigensystem(this, u_roe, lambda, R, L)

    ! absolute eigenvalues with first entropy fix of Harten and Hyman
    delta  = max(ZERO, lambda - lambda_l, lambda_r - lambda)
    lambda = max(abs(lambda), delta)

    ! absolute Jacobian
    do i = 1, 3
    do j = 1, 3
      abs_A(i,j) = sum(R(i,:) * lambda(:) * L(:,j))
    end do
    end do

    ! calculation of the Roe-Flux
    h_c = ( ConvectiveFlux(this, u_l) &
          + ConvectiveFlux(this, u_r) &
          + matmul(abs_A, u_l - u_r)  &
          ) * HALF

  end function NumericalConvectiveFlux

  !-----------------------------------------------------------------------------
  !> Calculates the Roe average of the Conservative Variables at two Points

  pure function RoeAverage(this, u_l, u_r) result(u_m)
    class(CL_Problem_CNS_1D), intent(in) :: this
    real(RNP), intent(in) :: u_l(:)
    real(RNP), intent(in) :: u_r(:)
    real(RNP) :: u_m(3)

    real(RNP) ::  r_l, v_l, T_l, H_l
    real(RNP) ::  r_r, v_r, T_r, H_r
    real(RNP) ::  rho_m, v_m, H_m

    r_l = sqrt(u_l(1))
    r_r = sqrt(u_r(1))
    rho_m = r_l * r_r

    call ConservativeToPrimitive(this, u_l, v=v_l, T=T_l)
    call ConservativeToPrimitive(this, u_r, v=v_r, T=T_r)
    v_m = (r_l*v_l + r_r*v_r) / (r_l + r_r)

    H_l = this%c_p * T_l + HALF * v_l * v_l
    H_r = this%c_p * T_r + HALF * v_r * v_r
    H_m = (r_l*H_l + r_r*H_r) / (r_l + r_r)

    u_m(1) = rho_m
    u_m(2) = rho_m * v_m
    u_m(3) = rho_m * (H_m + (this%gamma -1) * HALF * v_m * v_m) / this%gamma

  end function RoeAverage

  !-----------------------------------------------------------------------------
  !> Regularity filter for compressible flow

  subroutine RegularityFilter(this, cl_operator, u)
    class(CL_Problem_CNS_1D), intent(in)    :: this
    class(CL_Operator_1D),    intent(in)    :: cl_operator
    real(RNP), contiguous,    intent(inout) :: u(0:,:,:) !< u(0:po,1:ne,1:nc)

    real(RNP), allocatable :: VL(:,:), VL_inv(:,:)
    integer :: e, po

    if (this % regularization == 0) return

    associate(po => cl_operator%eop%po)

      allocate(VL(0:po,0:po), VL_inv(0:po,0:po))
      call cl_operator % eop % Get_Legendre_VDM(VL)
      call cl_operator % eop % Get_Inverse_Legendre_VDM(VL_inv)

      do e = 1, cl_operator % ne
        if (cl_operator % activity(e) > 0) then
          call ElementRegularityFilter(this, VL, VL_inv, u(:,e,:))
        end if
      end do

    end associate

  end subroutine RegularityFilter

  !-----------------------------------------------------------------------------
  !> Element regularity filter for compressible flow

  subroutine ElementRegularityFilter(this, VL, VL_inv, u)
    class(CL_Problem_CNS_1D), intent(in) :: this
    real(RNP), intent(in)    :: VL(0:,0:)     !< Legendre VDM
    real(RNP), intent(in)    :: VL_inv(0:,0:) !< inverse Legendre VDM
    real(RNP), intent(inout) :: u(0:,:)       !< element solution

    real(RNP) :: u_l(0:ubound(u,1),3)
    real(RNP) :: d_u(0:ubound(u,1),3)

    real(RNP) :: r_min = 1E3 * epsilon(ONE) ! min admissible density
    real(RNP) :: e_min = 1E3 * epsilon(ONE) ! min admissible internal energy
    real(RNP) :: e, r, rv
    real(RNP) :: c1, c2(3), c3(3), cc
    logical   :: filter(3)
    integer   :: po
    integer   :: i, l, n, ns, ss

    po = ubound(u,1)

    ! check for invalid density
    do i = 0, po
      if (u(i,1) < r_min) exit
    end do

    ! check for invalid internal energy
    if (i > po) then
      do i = 0, po
        r = u(i,1)
        e = (u(i,3) - HALF * u(i,2)**2 / r) / r
        if (e < e_min) exit
      end do
    end if

    ! return if no filtering is required
    if (i > po) return

    ! Legendre coefficients
    u_l = matmul(VL_inv, u)

    ! set initial filtered solution to average
    do i = 1, 3
      u(:,i) = u_l(0,i)
    end do

    ! filter and add higher degrees
    filter = .true.
    do l = 1, po

      ! nominal contribution
      do i = 1, 3
        d_u(:,i) = VL(:,l) * u_l(l,i)
      end do

      ! limit density contribution
      if (filter(1)) then
        c1 = ONE
        do i = 0, po
          if (d_u(i,1) < -epsilon(ONE)) then
            c1 = min(c1, (r_min - u(i,1))/d_u(i,1))
          end if
        end do
        c1 = max(c1, ZERO)
      else
        c1 = ZERO
      end if

      ! initialize filter coefficients for different scenarios
      if (filter(2)) then
        if (filter(3)) then
          c2 = [ ONE,   c1, ZERO ]
          c3 = [ ONE,  ONE,  ONE ]
          ns = 3
        else
          c2 = [  ONE, ZERO, ZERO ]
          c3 = [ ZERO, ZERO, ZERO ]
          ns = 1
        end if
      else if (filter(3)) then
        c2 = [ ZERO, ZERO, ZERO ]
        c3 = [  ONE, ZERO, ZERO ]
        ns = 1
      else
        ns = 0
      end if

      ! determine energy filter coefficients for scenarios
      if (filter(3)) then
        do n = 1, ns
        do i = 0, po
          if (d_u(i,3) < -epsilon(ONE)) then
            r  = u(i,1) + c1    * d_u(i,1)
            rv = u(i,2) + c2(n) * d_u(i,2)
            c3(n) = min(c3(n), (r*e_min + HALF*rv*rv/r)/d_u(i,3) - u(i,3))
          end if
        end do
        end do
      end if

      ! select scenario with largest admissible coefficients
      cc = 0
      ss = 0
      do n = 1, ns
        if (c3(n) < ZERO) cycle
        if (c2(n)**2 + c3(n)**2 > cc) then
          cc = c2(n)**2 + c3(n)**2
          ss = n
        end if
      end do

      filter(1) = c1 > ZERO
      if (ss > 0) then
        filter(2) = c2(ss) > ZERO
        filter(3) = c3(ss) > ZERO
      else
        filter(2) = .false.
        filter(3) = .false.
      end if

      if (this % regularization == 1) then
        ! strict regularization
        filter = all(filter)
      end if

      if (filter(1))  u(i,1) = u(i,1) + c1     * d_u(i,1)
      if (filter(2))  u(i,2) = u(i,2) + c2(ss) * d_u(i,2)
      if (filter(3))  u(i,3) = u(i,3) + c3(ss) * d_u(i,3)

      if (.not. any(filter)) exit

    end do

  end subroutine ElementRegularityFilter

  !=============================================================================

end module CL__Problem__CNS__1D
