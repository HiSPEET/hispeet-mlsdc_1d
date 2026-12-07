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

!> summary:  Moving front problem for Burgers equation
!> author:   Joerg Stiller
!> date:     2023/05/04
!>
!> This problem is based on an exact solution of Burgers equation in the domain
!> [-1,1]:
!>
!>       u(x,t) = 1 - tanh[(x + 0.5 - t) / (2ν)],
!>
!> given in
!> J.S. Hesthaven & T. Warburton, Nodal Discontinuous Galerkin Methods,
!> Springer 2008, on page 255.
!>
!> In the inviscid limit, the solution takes the form
!>
!>       u(x,t) = 2   for x < xs = t - 0.5 and
!>       u(x,t) = 0   for x > xs.
!>
!===============================================================================

module CL__Problem__Burgers__Moving_Front__1D

  use Kind_Parameters, only: RNP
  use Constants,       only: ONE, ZERO
  use Execution_Control
  use CL__Problem__Burgers__1D
  use CL__Operator__1D

  implicit none
  private

  public :: CL_Problem_Burgers_MovingFront_1D
  public :: CL_Problem_Burgers_MovingFront_Options_1D

  !-----------------------------------------------------------------------------
  !> Type for defining and handling 1D Burgers moving front problem

  type, extends(CL_Problem_Burgers_1D) :: CL_Problem_Burgers_MovingFront_1D
    real(RNP) :: a ! u(-inf)
    real(RNP) :: b ! u(+inf)
    real(RNP) :: c ! velocity of front
    real(RNP) :: o ! start position of front
    real(RNP) :: d
  contains

    procedure :: SetProblem
    procedure :: GetInitialValues
    procedure :: GetExactSolution
    procedure :: GetBoundaryValues

  end type CL_Problem_Burgers_MovingFront_1D

  !-----------------------------------------------------------------------------
  !> 1D Burgers moving front options

  type, extends(CL_Problem_Burgers_Options_1D) :: &
      CL_Problem_Burgers_MovingFront_Options_1D
  end type CL_Problem_Burgers_MovingFront_Options_1D

  !=============================================================================

contains

  !-----------------------------------------------------------------------------
  !> Initialization of the Burgers moving front problem

  subroutine SetProblem(this, file)
    class(CL_Problem_Burgers_MovingFront_1D), intent(inout) :: this
    character(len=*), optional, intent(in) :: file !< (*.prm)

    type(CL_Problem_Burgers_MovingFront_Options_1D) :: opt
    integer :: mode = 1
    namelist /burgers_moving_front_prm/ opt, mode

    logical :: exists, opened
    integer :: prm

    ! preset options ...........................................................

    opt % xb1 = -1
    opt % xb2 =  1
    opt % nu  =  0.1
    opt % bc  = ['D','N']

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
                  , 'CL__Problem__Burgers__Moving_Front__1D'      )
      end if

      ! read parameters ........................................................

      read(prm, nml=burgers_moving_front_prm)
      if (.not. opened) close(prm)

    end if

    ! set parameters ...........................................................

    ! initialize base type
    call this % Init_CL_Problem_Burgers_1D(opt)

    this % has_exact_solution = .true.

    ! set solution parameters
    select case (mode)
    case(1)
      ! standard settings for moving front
      this % a = 2.0
      this % b = 0.0
      this % c = 1.0
      this % o = -0.5
    case(2)
      ! stationary front at x=0
      this % a =  1.0
      this % b = -1.0
      this % c =  0.0
      this % o =  0.0
    case default
      call Error ( 'SetProblem'                            &
                 , 'mode parameter out of bounds'          &
                 , 'CL__Problem__Burgers__Moving_Front__1D')
    end select

    this % d = (this % a - this % b) / 2

  end subroutine SetProblem

  !---------------------------------------------------------------------------
  !> Provides the initial values u(x,0)

  subroutine GetInitialValues(this, cl_operator, u)
    class(CL_Problem_Burgers_MovingFront_1D), intent(in) :: this
    class(CL_Operator_1D), intent(in)  :: cl_operator
    real(RNP), contiguous, intent(out) :: u(0:,:,:) !< u⁰(0:po,1:n1,1:nc)

    u(:,:,1) = ExactSolution(this, this%nu, cl_operator%x, ZERO)

  end subroutine GetInitialValues

  !-----------------------------------------------------------------------------
  !> Exact solution u(x,t)

  subroutine GetExactSolution(this, cl_operator, t, u)
    class(CL_Problem_Burgers_MovingFront_1D), intent(in) :: this
    class(CL_Operator_1D), intent(in)  :: cl_operator
    real(RNP),             intent(in)  :: t
    real(RNP), contiguous, intent(out) :: u(0:,:,:) !< u(x,t) at mesh points

    u(:,:,1) = ExactSolution(this, this%nu, cl_operator%x, t)

  end subroutine GetExactSolution

  !---------------------------------------------------------------------------
  !> Provides the left and right boundary values for time t

  subroutine GetBoundaryValues(this, t, bv)
    class(CL_Problem_Burgers_MovingFront_1D), intent(in) :: this
    real(RNP), intent(in)  :: t       !< time
    real(RNP), intent(out) :: bv(:,:) !< boundary values

    ! left boundary
    select case(this % bc(1))
    case('D')
      bv(1,1) = ExactSolution(this, this%nu, this%xb1, t)
    case('N')
      bv(1,1) = ExactDerivative(this, this%nu, this%xb1, t)
    case('S')
      bv(1,1) = ExactSolution(this, this%nu, this%xb1, t = ZERO)
    case default
      bv(1,1) = 0
    end select

    ! right boundary
    select case(this % bc(2))
    case('D')
      bv(1,2) = ExactSolution(this, this%nu, this%xb2, t)
    case('N')
      bv(1,2) = ExactDerivative(this, this%nu, this%xb2, t)
    case('S')
      bv(1,2) = ExactSolution(this, this%nu, this%xb2, t = ZERO)
    case default
      bv(1,2) = 0
    end select

  end subroutine GetBoundaryValues

  !-----------------------------------------------------------------------------
  !> Exact solution u(x,t)

  elemental function ExactSolution(this, nu, x, t) result(u)
    class(CL_Problem_Burgers_MovingFront_1D), intent(in) :: this
    real(RNP), intent(in) :: nu
    real(RNP), intent(in) :: x
    real(RNP), intent(in) :: t
    real(RNP) :: u

    if (nu > 0) then
      u = this%c - this%d * tanh((x - this%o - this%c * t) * this%d / (2*nu))
    else
      if (x < this%c * t + this%o) then
        u = this % a
      else
        u = this % b
      end if
    end if

  end function ExactSolution

  !-----------------------------------------------------------------------------
  !> Exact viscous flux q = ν ∂u/∂x(x,t)

  elemental function ExactDerivative(this, nu, x, t) result(q)
    class(CL_Problem_Burgers_MovingFront_1D), intent(in) :: this
    real(RNP), intent(in) :: nu
    real(RNP), intent(in) :: x
    real(RNP), intent(in) :: t
    real(RNP) :: q

    if (nu > 0) then
      q = this%d**2 / (2*nu) &
        * (tanh((x - this%o - this%c*t) * this%d / (2*nu))**2 - ONE)
    else
      q = 0
    end if

  end function ExactDerivative

  !=============================================================================

end module CL__Problem__Burgers__Moving_Front__1D
