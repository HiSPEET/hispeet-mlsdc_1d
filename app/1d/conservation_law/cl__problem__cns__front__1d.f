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

!> summary:  Advecting thermal front for the compressible Navier-Stokes equations
!> author:   Erik Pfister-Hoffmann
!> date:     2026/11/04
!===============================================================================

module CL__Problem__CNS__Front__1D

  use Kind_Parameters, only: RNP
  use Constants,       only: PI, ZERO
  use Execution_Control
  use CL__Problem__CNS__1D
  use CL__Operator__1D

  implicit none
  private

  public :: CL_Problem_CNS_Front_1D
  public :: CL_Problem_CNS_Front_Options_1D

  !-----------------------------------------------------------------------------
  !> Type defining a diffusing thermal front with v = v_0 and p = p_0
  !>
  !> T = T_0 + dT * erf((x-v_0*t) / sqrt(delta**2 + 4*alpha*t)),
  !> alpha = lambda / (rho_0*c_p), rho_0 = p_0 / (r_gas*T_0).
  !> The initial width delta corresponds to a positive diffusion time shift.
  !> Sources make this advection-diffusion profile an exact solution of the
  !> full CNS equations at constant pressure and velocity.

  type, extends(CL_Problem_CNS_1D) :: CL_Problem_CNS_Front_1D

    real(RNP) :: v_0    !< velocity
    real(RNP) :: p_0    !< pressure
    real(RNP) :: T_0    !< mean temperature
    real(RNP) :: dT     !< temperature half-jump
    real(RNP) :: delta  !< initial thickness of the layer
    real(RNP) :: alpha  !< thermal diffusivity at the mean state

  contains

    procedure :: SetProblem
    procedure :: GetInitialValues
    procedure :: GetBoundaryValues
    procedure :: GetSources
    procedure :: GetExactSolution

  end type CL_Problem_CNS_Front_1D

  !-----------------------------------------------------------------------------
  !> Diffusing front options

  type, extends(CL_Problem_CNS_Options_1D) :: CL_Problem_CNS_Front_Options_1D

    real(RNP) :: v_0   =    1        !< velocity
    real(RNP) :: p_0   = 1000        !< pressure
    real(RNP) :: T_0   =   15        !< mean temperature
    real(RNP) :: dT    =    5        !< temperature half-jump
    real(RNP) :: delta =    1E-1_RNP !< initial thickness of the layer

  end type CL_Problem_CNS_Front_Options_1D

contains

  !---------------------------------------------------------------------------
  !> Initialization of the flow problem

  subroutine SetProblem(this, file)
    class(CL_Problem_CNS_Front_1D), intent(inout) :: this
    character(len=*), optional, intent(in) :: file !< (*.prm)

    type(CL_Problem_CNS_Front_Options_1D) :: opt
    namelist/cns_front_prm/ opt

    logical :: exists, opened
    integer :: prm

    ! preset options ...........................................................

    opt % xb1 = -1
    opt % xb2 =  1
    opt % bc  = 'S'

    ! check for input file .....................................................

    if (present(file)) then

      inquire(file=trim(file)//'.prm', exist=exists, opened=opened, number=prm)

      if (exists .and. .not. opened) then
        open(newunit=prm, file=trim(file)//'.prm', action='READ')
      else if (opened) then
        rewind(prm)
      else
        call Error( 'SetProblem'                                  &
                  , 'Input file "'//trim(file)//'.prm" not found' &
                  , 'CL__Problem__CNS__Front__1D'                 )
      end if

      ! read parameters ........................................................

      read(prm, nml=cns_front_prm)
      if (.not. opened) close(prm)

    end if

    ! set parameters ...........................................................

    if (opt % p_0 <= 0 .or. opt % T_0 <= abs(opt % dT) &
        .or. opt % delta <= 0) then
      call Error( 'SetProblem'                                      &
                , 'Requires p_0 > 0, T_0 > abs(dT), and delta > 0' &
                , 'CL__Problem__CNS__Front__1D'                     )
    end if

    ! initialize base type
    call this % Init_CL_Problem_CNS_1D(opt)

    ! specific parameters
    this % v_0   = opt % v_0
    this % p_0   = opt % p_0
    this % T_0   = opt % T_0
    this % dT    = opt % dT
    this % delta = opt % delta
    this % alpha = this % lambda * this % r_gas * this % T_0 &
                 / (this % p_0 * this % c_p)

    this % has_exact_solution = .true.

  end subroutine SetProblem

  !-----------------------------------------------------------------------------
  !> Provides the initial values u(x,0)

  subroutine GetInitialValues(this, cl_operator, u)
    class(CL_Problem_CNS_Front_1D), intent(in) :: this
    class(CL_Operator_1D), intent(in)  :: cl_operator
    real(RNP), contiguous, intent(out) :: u(0:,:,:) !< u⁰(0:po,1:ne,1:nc)

    call GetExactSolution(this, cl_operator, ZERO, u)

  end subroutine GetInitialValues

  !-----------------------------------------------------------------------------
  !> Provides boundary values from the exact solution at time t

  subroutine GetBoundaryValues(this, t, bv)
    class(CL_Problem_CNS_Front_1D), intent(in) :: this
    real(RNP), intent(in)  :: t       !< time
    real(RNP), intent(out) :: bv(:,:) !< boundary values

    real(RNP) :: T_b, width

    if (any(this % bc /= 'S')) then
      call Error( 'GetBoundaryValues'                &
                , 'This problem requires S BC'      &
                , 'CL__Problem__CNS__Front__1D'      )
    else

      associate( xb1   => this % xb1   &
               , xb2   => this % xb2   &
               , v_0   => this % v_0   &
               , p_0   => this % p_0   &
               , T_0   => this % T_0   &
               , dT    => this % dT    &
               , delta => this % delta &
               , alpha => this % alpha )

        width = sqrt(delta**2 + 4 * alpha * t)

        ! left
        T_b = T_0 + dT * erf((xb1 - v_0*t) / width)
        call this % PrimitiveToConservative(v_0, T_b, p_0, bv(:,1))

        ! right
        T_b = T_0 + dT * erf((xb2 - v_0*t) / width)
        call this % PrimitiveToConservative(v_0, T_b, p_0, bv(:,2))

      end associate
    end if

  end subroutine GetBoundaryValues

  !-----------------------------------------------------------------------------
  !> Provides the manufactured sources
  !>
  !> T_t + v_0*T_x = alpha*T_xx. The material density derivative is
  !> s_rho = -p_0*alpha*T_xx/(r_gas*T**2). At constant v_0 and p_0,
  !> f_s = [s_rho, v_0*s_rho, v_0**2/2*s_rho - lambda*T_xx].

  subroutine GetSources(this, cl_operator, t, u, f_s)
    class(CL_Problem_CNS_Front_1D), intent(in) :: this
    class(CL_Operator_1D), intent(in)  :: cl_operator !< provides x
    real(RNP),             intent(in)  :: t           !< time
    real(RNP), contiguous, intent(in)  :: u(0:,:,:)   !< u(x,t)
    real(RNP), contiguous, intent(out) :: f_s(0:,:,:) !< sources

    real(RNP) :: T_xx, T_i, width, z
    integer   :: e, i

    associate( x      => cl_operator % x        &
             , ne     => cl_operator % ne       &
             , po     => cl_operator % eop % po &
             , r_gas  => this % r_gas           &
             , lambda => this % lambda          &
             , v_0    => this % v_0             &
             , p_0    => this % p_0             &
             , T_0    => this % T_0             &
             , dT     => this % dT              &
             , delta  => this % delta           &
             , alpha  => this % alpha           )

      width = sqrt(delta**2 + 4 * alpha * t)

      do e = 1, ne
      do i = 0, po
        z    = (x(i,e) - v_0*t) / width
        T_i  = T_0 + dT * erf(z)
        T_xx = -4 * dT * z * exp(-z*z) / (sqrt(PI) * width**2)

        f_s(i,e,1) = -p_0 * alpha * T_xx / (r_gas * T_i**2)
        f_s(i,e,2) = v_0 * f_s(i,e,1)
        f_s(i,e,3) = v_0**2 / 2 * f_s(i,e,1) - lambda * T_xx
      end do
      end do

    end associate

    ! avoid compiler warning
    if (size(u) > 0) return

  end subroutine GetSources

  !-----------------------------------------------------------------------------
  !> Provides the exact solution u(x,t)

  subroutine GetExactSolution(this, cl_operator, t, u)
    class(CL_Problem_CNS_Front_1D), intent(in) :: this
    class(CL_Operator_1D), intent(in)  :: cl_operator
    real(RNP),             intent(in)  :: t
    real(RNP), contiguous, intent(out) :: u(0:,:,:) !< u(x,t) at mesh points

    real(RNP) :: T_i, width
    integer   :: e, i

    associate( x     => cl_operator % x        &
             , ne    => cl_operator % ne       &
             , po    => cl_operator % eop % po &
             , v_0   => this % v_0             &
             , p_0   => this % p_0             &
             , T_0   => this % T_0             &
             , dT    => this % dT              &
             , delta => this % delta           &
             , alpha => this % alpha           )

      width = sqrt(delta**2 + 4 * alpha * t)

      do e = 1, ne
      do i = 0, po
        T_i = T_0 + dT * erf((x(i,e) - v_0*t) / width)
        call this % PrimitiveToConservative(v_0, T_i, p_0, u(i,e,:))
      end do
      end do

    end associate

  end subroutine GetExactSolution

  !=============================================================================

end module CL__Problem__CNS__Front__1D
