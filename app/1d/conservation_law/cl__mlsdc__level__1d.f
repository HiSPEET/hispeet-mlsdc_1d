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

!> summary:  MLSDC level of 1D conservation laws
!> author:   Joerg Stiller, Erik Pfister-Hoffmann
!> date:     2023/08/22
!===============================================================================

module CL__MLSDC__Level__1D
  use Kind_Parameters
  use Constants
  use Array_Assignments
  use Execution_Control
  use HP__Refinement_Operator__1D
  use HP__Coarsening_Operator__1D
  use CL__Problem__1D
  use CL__Operator__1D
  use CL__Time_Integrator__1D
  use CL__SDC__Method__1D
  use CL__SDC__Method__Euler__1D
  use CL__SDC__Method__ISD1__1D

  implicit none
  private

  !-----------------------------------------------------------------------------
  !> Type for keeping one level of the MLSDC data structure

  type, public :: CL_MLSDC_Level_1D

    logical :: is_root  !< T if root (bottom) level mesh
    logical :: is_top   !< T if top level mesh

    integer :: p_space  !< polynomial degree in space
    integer :: n_space  !< number of elements in space
    integer :: p_time   !< polynomial degree in time
    integer :: m_time   !< number of subintervals per time step
    integer :: n_time   !< number of steps in time
    integer :: n_stage  !< number of SI stages

    ! discretization and solvers ...............................................

    class(CL_Problem_1D),    pointer     :: cl_problem   !< same for all levels
    class(CL_Operator_1D),   allocatable :: cl_operator
    class(CL_SDC_Method_1D), allocatable :: cl_sdc

    ! transfer operators .......................................................

    type(HP_RefinementOperator_1D) :: iop_cf_x !< C-F interpolation in x
    type(HP_RefinementOperator_1D) :: iop_cf_t !< C-F interpolation in t

    type(HP_CoarseningOperator_1D) :: pop_fc_x !< F-C projection in x
    type(HP_CoarseningOperator_1D) :: pop_fc_t !< F-C projection in t

  contains

    procedure :: GetTimeMesh    !< get the time mesh points
    procedure :: GetResidual    !< compute multi-step collocation residual
    procedure :: ApplyOperator  !< application of operator
    procedure :: ApplyPredictor !< application of SDC predictor
    procedure :: ApplyCorrector !< application of SDC corrector
    procedure :: Interpolate_CF !< solution interpolation to next finer   level
    procedure :: InterpolateInitial_CF
      !< interpolation of omitted initial values to next finer level
    procedure :: Project_FC     !< solution interpolation to next coarser level
    procedure :: Restrict_FC    !< residual restriction from next finer   level

  end type CL_MLSDC_Level_1D

  ! constructor
  interface CL_MLSDC_Level_1D
    module procedure New_CL_MLSDC_Level_1D
  end interface

  !-----------------------------------------------------------------------------
  !> Options for CL_MLSDC_Level_1D initialization

  type, public :: CL_MLSDC_Level_Options_1D

    integer :: p_space = -1 !< polynomial degree in space
    integer :: n_space = -1 !< number of elements in space
    integer :: p_time  = -1 !< polynomial degree in time
    integer :: n_time  = -1 !< number of steps in time
    integer :: n_stage = -1 !< number of SI predictor stages

    type(CL_Operator_Options_1D) :: cl_operator

    class(CL_TimeIntegrator_Options_1D), allocatable :: cl_pre
    class(CL_SDC_Options_1D),            allocatable :: cl_sdc

    type(HP_RefinementOptions_1D) :: iop_cf_x
    type(HP_RefinementOptions_1D) :: iop_cf_t

    type(HP_CoarseningOptions_1D) :: pop_fc_x
    type(HP_CoarseningOptions_1D) :: pop_fc_t

  end type CL_MLSDC_Level_Options_1D

  !=============================================================================
  ! module procedures

  interface

    !---------------------------------------------------------------------------
    !> Application of the SDC predictor

    module subroutine ApplyPredictor(this, dt, t_0, u)
      class(CL_MLSDC_Level_1D), intent(in) :: this
      real(RNP), intent(in)    :: dt             !< size of the time slice
      real(RNP), intent(in)    :: t_0            !< start time of the slice
      real(RNP), intent(inout) :: u(0:,:,:,0:,:) !< approximate solution
    end subroutine ApplyPredictor

    !---------------------------------------------------------------------------
    !> Application of the SDC corrector

    module subroutine ApplyCorrector(this, dt, t_0, G, u, n_sweep)
      class(CL_MLSDC_Level_1D), intent(in) :: this
      real(RNP), intent(in)    :: dt             !< size of the time slice
      real(RNP), intent(in)    :: t_0            !< start time of the slice
      real(RNP), intent(in)    :: G(0:,:,:,0:,:) !< FAS defect correction
      real(RNP), intent(inout) :: u(0:,:,:,0:,:) !< approximate solution
      integer,   intent(in)    :: n_sweep        !< number of sweeps
    end subroutine ApplyCorrector

    !---------------------------------------------------------------------------
    !> Application of the operator

    module subroutine ApplyOperator(this, dt, t_0, u, r, ref)
      class(CL_MLSDC_Level_1D), intent(in) :: this
      real(RNP), intent(in)  :: dt             !< size of the time slice
      real(RNP), intent(in)  :: t_0            !< start time of the slice
      real(RNP), intent(in)  :: u(0:,:,:,0:,:) !< approximate solution
      real(RNP), intent(out) :: r(0:,:,:,0:,:) !< u after operator applied
      logical, optional, intent(in) :: ref
    end subroutine ApplyOperator

    !---------------------------------------------------------------------------
    !> Residual of the collocation method

    module subroutine GetResidual(this, dt, t_0, g, u, r)
      class(CL_MLSDC_Level_1D), intent(in) :: this !< MLSDC level
      real(RNP), intent(in)  :: dt             !< size of the time slice
      real(RNP), intent(in)  :: t_0            !< start time of the slice
      real(RNP), intent(in)  :: g(0:,:,:,0:,:) !< FAS RHS
      real(RNP), intent(in)  :: u(0:,:,:,0:,:) !< approximate solution
      real(RNP), intent(out) :: r(0:,:,:,0:,:) !< residual
    end subroutine GetResidual

    !---------------------------------------------------------------------------
    !> Coarse-to-fine space-time interpolation of solution-like variables

    module subroutine Interpolate_CF(this, u_c, u_f, complete)
      class(CL_MLSDC_Level_1D), intent(in) :: this !< coarse level
      real(RNP), intent(in)    :: u_c(0:,:,:,0:,:) !< coarse solution variable
      real(RNP), intent(inout) :: u_f(0:,:,:,0:,:) !< fine solution variable
      logical,   intent(in)    :: complete !< T/F for all/refined elements
    end subroutine Interpolate_CF

    !---------------------------------------------------------------------------
    !> Coarse-to-fine interpolation of omitted initial values

    module subroutine InterpolateInitial_CF(this, u_c, u_f)
      class(CL_MLSDC_Level_1D), intent(in) :: this !< coarse level
      real(RNP), intent(in)    :: u_c(0:,:,:,0:,:) !< coarse solution variable
      real(RNP), intent(inout) :: u_f(0:,:,:,0:,:) !< fine solution variable
    end subroutine InterpolateInitial_CF

    !---------------------------------------------------------------------------
    !> Fine-to-coarse space-time projection of solution-like variables

    module subroutine Project_FC(this, u_f, u_c)
      class(CL_MLSDC_Level_1D), intent(in) :: this !< coarse level
      real(RNP), intent(in)    :: u_f(0:,:,:,0:,:) !< fine solution variable
      real(RNP), intent(inout) :: u_c(0:,:,:,0:,:) !< coarse solution variable
    end subroutine Project_FC

    !---------------------------------------------------------------------------
    !> Fine-to-coarse restriction of residual-like variables

    module subroutine Restrict_FC(this, r_f, r_c)
      class(CL_MLSDC_Level_1D), intent(in) :: this !< coarse level
      real(RNP), intent(in)    :: r_f(0:,:,:,0:,:) !< fine residual variable
      real(RNP), intent(inout) :: r_c(0:,:,:,0:,:) !< coarse residual variable
    end subroutine Restrict_FC

  end interface

contains

  !-----------------------------------------------------------------------------
  !> Returns a new CL_MLSDC_Level_1D object

  function New_CL_MLSDC_Level_1D(opt, cl_problem) result(this)
    class(CL_MLSDC_Level_Options_1D), intent(in) :: opt
    class(CL_Problem_1D), target,     intent(in) :: cl_problem
    type(CL_MLSDC_Level_1D) :: this

    call Init_CL_MLSDC_Level_1D(this, opt, cl_problem)

  end function New_CL_MLSDC_Level_1D

  !-----------------------------------------------------------------------------
  !> Inititialization of an MLSDC level

  subroutine Init_CL_MLSDC_Level_1D(this, opt, cl_problem)
    class(CL_MLSDC_Level_1D),         intent(inout) :: this
    class(CL_MLSDC_Level_Options_1D), intent(in)    :: opt
    class(CL_Problem_1D), target,     intent(in)    :: cl_problem

    ! safeguard ................................................................

    if (.not. allocated(opt % cl_pre)) then
      call Error( 'Init_CL_MLSDC_Level_1D', 'opt % cl_pre not allocated')
    end if

    if (.not. allocated(opt % cl_sdc)) then
      call Error( 'Init_CL_MLSDC_Level_1D', 'opt % cl_sdc not allocated')
    end if

    ! parameters ...............................................................

    this % is_root = opt % pop_fc_x % po_c <= 0 .or. opt % pop_fc_t % po_c <= 0
    this % is_top  = opt % iop_cf_x % po_f <= 0 .or. opt % iop_cf_t % po_f <= 0

    this % p_space = opt % p_space
    this % n_space = opt % n_space
    this % p_time  = opt % p_time
    this % n_time  = opt % n_time
    this % n_stage = opt % n_stage

    ! discretization and solvers ...............................................

    this % cl_problem   => cl_problem
    this % cl_operator  =  CL_Operator_1D(opt % cl_operator)

    select type(sdc_opt => opt % cl_sdc)
    type is(CL_SDC_Options_Euler_1D)
      this % cl_sdc = CL_SDC_Method_Euler_1D(opt % cl_pre, sdc_opt)
    type is(CL_SDC_Options_ISD1_1D)
      this % cl_sdc = CL_SDC_Method_ISD1_1D(opt % cl_pre, sdc_opt)
    end select

    this % m_time = this % cl_sdc % n_sub

    this % cl_sdc % diffusion_r_red  = 1e-10   !< residual reduction
    this % cl_sdc % diffusion_r_max  = 1e-12   !< max residual

    ! default: all elements refined if not top
    if (.not. this % is_top) then
      this % cl_operator % refinement = 1
    end if

    ! transfer operators .......................................................

    if (.not. this % is_top) then
      this % iop_cf_x = HP_RefinementOperator_1D(opt % iop_cf_x)
      this % iop_cf_t = HP_RefinementOperator_1D(opt % iop_cf_t)
    end if

    if (.not. this % is_root) then
      this % pop_fc_x = HP_CoarseningOperator_1D(opt % pop_fc_x)
      this % pop_fc_t = HP_CoarseningOperator_1D(opt % pop_fc_t)
    end if

  end subroutine Init_CL_MLSDC_Level_1D

  !-----------------------------------------------------------------------------
  !> Get the time mesh points

  subroutine GetTimeMesh(this, t_0, t_1, t)
    class(CL_MLSDC_Level_1D), intent(in)  :: this
    real(RNP),                intent(in)  :: t_0    !< start time
    real(RNP),                intent(in)  :: t_1    !< end time
    real(RNP), allocatable,   intent(out) :: t(:,:) !< time mesh points

    real(RNP) :: dt
    integer   :: n

    associate( m_time => this % m_time &
             , n_time => this % n_time &
             , cl_sdc => this % cl_sdc )

      allocate(t(0:m_time,1:n_time))

      dt = (t_1 - t_0) / n_time

      do n = 1, n_time
        t(0:,n) = cl_sdc % SubintervalPoints(t_0 + (n-1)*dt, dt)
      end do

    end associate

  end subroutine GetTimeMesh

  !=============================================================================

end module CL__MLSDC__Level__1D
