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

!> summary:  Shock Tube Problem for the compressible Navier-Stokes equations
!> author:   Benedikt Wex, Joerg Stiller
!> date:     2023/12/14
!===============================================================================

module CL__Problem__CNS__Shock_Tube__1D

  use Kind_Parameters, only: RNP
  use Constants,       only: ZERO
  use Execution_Control
  use CL__Problem__CNS__1D
  use CL__Operator__1D

  implicit none
  private

  public :: CL_Problem_CNS_ShockTube_1D
  public :: CL_Problem_CNS_ShockTube_Options_1D

  !-----------------------------------------------------------------------------
  !> Type defining the Shock Tube Problem

  type, extends(CL_Problem_CNS_1D) :: CL_Problem_CNS_ShockTube_1D

    real(RNP) :: x_m   !< initial shock position
    real(RNP) :: p_l   !< pressure left of shock
    real(RNP) :: p_r   !< pressure right of shock
    real(RNP) :: rho_l !< density right of shock
    real(RNP) :: rho_r !< density left of shock

  contains

    procedure :: SetProblem
    procedure :: GetInitialValues
    procedure :: GetBoundaryValues

  end type CL_Problem_CNS_ShockTube_1D

  !-----------------------------------------------------------------------------
  !> Shock Tube Problem options

  type, extends(CL_Problem_CNS_Options_1D) :: &
      CL_Problem_CNS_ShockTube_Options_1D

    real(RNP) :: x_m   = 0.500_RNP !< initial shock position
    real(RNP) :: p_l   = 1.000_RNP !< pressure left of shock
    real(RNP) :: p_r   = 0.100_RNP !< pressure right of shock
    real(RNP) :: rho_l = 1.000_RNP !< density right of shock
    real(RNP) :: rho_r = 0.125_RNP !< density left of shock

  end type CL_Problem_CNS_ShockTube_Options_1D

contains

  !---------------------------------------------------------------------------
  !> Initialization of the problem

  subroutine SetProblem(this, file)
    class(CL_Problem_CNS_ShockTube_1D), intent(inout) :: this
    character(len=*), optional, intent(in) :: file !< (*.prm)

    type(CL_Problem_CNS_ShockTube_Options_1D) :: opt
    namelist/cns_shock_tube_prm/ opt

    logical :: exists, opened
    integer :: prm

    ! preset options ...........................................................

    opt % xb1 =  0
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
                  , 'CL__Problem__CNS__Shock_Tube__1D'            )
      end if

      ! read parameters ........................................................

      read(prm, nml=cns_shock_tube_prm)
      if (.not. opened) close(prm)

    end if

    ! set parameters ...........................................................

    ! initialize base type
    call this % Init_CL_Problem_CNS_1D(opt)

    ! specific parameters
    this % x_m   = opt % x_m
    this % p_l   = opt % p_l
    this % p_r   = opt % p_r
    this % rho_l = opt % rho_l
    this % rho_r = opt % rho_r

  end subroutine SetProblem

  !-----------------------------------------------------------------------------
  !> Provides the initial values u(x,0)

  subroutine GetInitialValues(this, cl_operator, u)
    class(CL_Problem_CNS_ShockTube_1D), intent(in) :: this
    class(CL_Operator_1D), intent(in)  :: cl_operator
    real(RNP), contiguous, intent(out) :: u(0:,:,:) !< u⁰(0:po,1:ne,1:nc)

    real(RNP), dimension(3) :: u_l, u_r
    real(RNP) :: T_l, T_r
    integer   :: e, i

    associate( po => cl_operator % eop % po &
             , ne => cl_operator % ne       &
             , x  => cl_operator % x        )

      T_l = this%p_l / (this%r_gas * this%rho_l)
      call this % PrimitiveToConservative(ZERO, T_l, this%p_l, u_l)

      T_r = this%p_r / (this%r_gas * this%rho_r)
      call this % PrimitiveToConservative(ZERO, T_r, this%p_r, u_r)

      do e = 1, ne
      do i = 0, po
        if (x(i,e) < this % x_m) then
          u(i,e,:) = u_l
        else
          u(i,e,:) = u_r
        end if
      end do
      end do

    end associate

  end subroutine GetInitialValues

  !-----------------------------------------------------------------------------
  !> Provides boundary values as Values from inside of the domain

  subroutine GetBoundaryValues(this, t, bv)
    class(CL_Problem_CNS_ShockTube_1D), intent(in)  :: this
    real(RNP), intent(in)  :: t       !< time
    real(RNP), intent(out) :: bv(:,:) !< boundary values

    real(RNP) :: T_b

    if (any(this % bc /= 'S')) then
      call Error( 'GetBoundaryValues'                 &
                , 'This problem requires constant BC' &
                , 'CL__Problem__CNS__Shock_Tube__1D'  )
    else

       ! left
       T_b = this%p_l/(this%r_gas * this%rho_l)
       call this % PrimitiveToConservative(ZERO, T_b, this%p_l, bv(:,1))

       ! right
       T_b = this%p_r/(this%r_gas * this%rho_r)
       call this % PrimitiveToConservative(ZERO, T_b, this%p_r, bv(:,2))

    end if

    ! avoid compiler warning
    if (t > 0) return

  end subroutine GetBoundaryValues

  !=============================================================================

end module CL__Problem__CNS__Shock_Tube__1D
