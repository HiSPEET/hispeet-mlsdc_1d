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

!> summary:  Multilevel SDC method for incompressible flows
!> author:   Erik Pfister
!> date:     2026/04/22
!===============================================================================

module ML__INS__SDC__3D

  use Kind_Parameters
  use Execution_Control
  use Logging_Levels
  use XMPI

  use INS__Problem__3D
  use INS__Operator__3D

  use ML__Mesh__3D
  use ML__Mesh_Operators__3D
  use ML__Spacetime_Operators__3D

  use ML__Mesh_Variable__3D
  use Mesh_Variable__3D
  use Spacetime_Variable__3D
  use ML__Spacetime_Boundary_Variable__3D
  use Boundary_Variable__3D
  use ML__Spacetime_Variable__3D

  use ML__DG__Elliptic_Solver__3D

  use Spectral_Deferred_Correction

  implicit none
  private

  public :: ML_INS_SDC_Method_3D
  public :: ML_INS_SDC_Options_3D

  !=============================================================================
  ! Types

  integer, parameter :: max_n_level = 20

  !-----------------------------------------------------------------------------
  !> Multilevel SDC method for incompressible Navier-Stokes problems

  type :: ML_INS_SDC_Method_3D

    !> optional pointer to multilevel mesh hierarchy
    !> may be redundant since contained in ml_op_u
    type(ML_Mesh_3D), pointer :: ml_mesh
    
    !>........ 
    type(ML_SpacetimeOperators_3D) :: ml_op_u

    !> only required for mixed-orde
    type(ML_SpacetimeOperators_3D), allocatable :: ml_op_p

    !> multilevel elliptic pressure solvers
    type(ML_DG_EllipticSolver_3D), allocatable :: ml_solver_p

    !> Problem 
    class(INS_Problem_3D), pointer :: problem

    !> INS spatial operators on all levels
    type(INS_Operator_3D), allocatable :: ins_op(:)

    !> SDC method !!!!!!!!!!!?????? on every level?!
    class(SDC_Method), allocatable :: sdc(:)

    !> ???????????????????
    character :: fc_project !< fine-to-coarse projection method
    logical   :: dc_bulk    !< defect correction w/wo bulk diffusion
    logical   :: transfer_divergence_diagnostics
    !integer, allocatable :: po_t(:)    !< number of fine sub-time nodes
    !integer, allocatable :: ne_t(:)    !< number of time steps
    integer   :: po_t(max_n_level)    !< number of fine sub-time nodes
    integer   :: ne_t(max_n_level)    !< number of time steps
    character(2) :: nodes_t = 'RR'     !< sub-time nodes

  contains

    procedure :: Init_ML_INS_SDC_Method_3D

    !---------------------------------------------------------------------------
    ! SDC routines

    procedure :: SDC_Predictor
    procedure :: SDC_Corrector
    procedure :: SDC_ApplyOperator
    procedure :: SDC_GetResidual
    procedure :: SDC_InitStep
    procedure :: SDC_FinalizeStep
    procedure :: MG_V_Cycle
    procedure :: MG_Start

  end type ML_INS_SDC_Method_3D

  !-----------------------------------------------------------------------------
  ! Constructor interface
  interface ML_INS_SDC_Method_3D
    module procedure New_ML_INS_SDC_Method_3D
  end interface

  !-----------------------------------------------------------------------------
  !> Multilevel SDC options

  type :: ML_INS_SDC_Options_3D

    logical   :: mixed      = .false.  !< T/F: use mixed/equal order for (v,p)
    integer   :: fc_smooth  = 0       !< fine-to-coarse jump smoothing {0,1,2}
    character :: fc_project = 'I'     !< fine-to-coarse projection method {I,P}
    logical   :: dc_bulk    = .false. !< defect correction w/wo bulk diffusion
    logical   :: transfer_divergence_diagnostics = .false.
      !< print divergence around MLSDC space-time transfers
    !!!!!!!!!!!!!!!!!!!!!!!!!?????????????
    integer   :: n_sweeps   = 1       !< number of SDC sweeps per step
    !integer, allocatable :: po_t(:)    !< number of fine sub-time nodes
    !integer, allocatable :: ne_t(:)    !< number of time steps
    integer :: po_t(max_n_level)    !< number of fine sub-time nodes
    integer :: ne_t(max_n_level)    !< number of time steps
    character(2) :: nodes_t = 'RR'     !< sub-time nodes

    type(ML_DG_EllipticOptions_3D) :: ml_solver_p !< ML pressure solver options
    type(INS_OperatorOptions_3D)   :: ins         !< INS operator options

  contains

    procedure :: Bcast => Bcast_ML_INS_SDC_Options_3D

  end type ML_INS_SDC_Options_3D

  !=============================================================================
  ! Interfaces to submodule procedures

  interface

    !---------------------------------------------------------------------------
    ! SDC predictor

    module subroutine SDC_Predictor( this, l, t, dt, u0, u_sdc )

      class(ML_INS_SDC_Method_3D), intent(in) :: this
      !< ML SDC method
      integer, intent(in) :: l
      !< level index
      real(RNP), intent(in) :: t
      !< start time
      real(RNP), intent(in) :: dt
      !< time-step size
      class(MeshVariable_3D), intent(in) :: u0
      !< initial values
      class(SpacetimeVariable_3D), intent(inout) :: u_sdc
      !< spacetime solution;

    end subroutine SDC_Predictor

    !---------------------------------------------------------------------------
    ! SDC corrector

    module subroutine SDC_Corrector                 &
      ( this, l, t, dt, bv_x_sdc, bv_u_sdc, u_sdc   &
      , u0, f_s_sdc, n_sweep, mu_sdc, nu_sdc, g_sdc )

      class(ML_INS_SDC_Method_3D), intent(in) :: this !< ML SDC method
      integer,                     intent(in) :: l    !< level index
      real(RNP),                   intent(in) :: t    !< start time
      real(RNP),                   intent(in) :: dt   !< time-step size
      type(BoundaryVariable_3D), intent(in) :: bv_x_sdc(:,0:)
      !< spacetime x boundary values
      type(BoundaryVariable_3D), intent(in) :: bv_u_sdc(:,0:)
      !< spacetime u boundary values
      class(SpacetimeVariable_3D), intent(inout) :: u_sdc
      !< spacetime solution
      class(MeshVariable_3D), intent(in) :: u0
      !< initial values
      class(SpacetimeVariable_3D), intent(in) :: f_s_sdc
      !< spacetime RHS
      integer, intent(in) :: n_sweep
      !< sweep number
      class(SpacetimeVariable_3D), intent(inout) :: mu_sdc
      !< spacetime bulk viscosity
      class(SpacetimeVariable_3D), intent(inout) :: nu_sdc
      !< spacetime shear viscosity
      class(SpacetimeVariable_3D), optional, intent(in) :: g_sdc
      !< spacetime FAS RHS

    end subroutine SDC_Corrector

    !---------------------------------------------------------------------------
    ! SDC operator

    module subroutine SDC_ApplyOperator &
      ( this, l, t, dt, bv_sdc, mu_sdc, nu_sdc, u_sdc, u0, r_sdc )

      class(ML_INS_SDC_Method_3D), intent(in) :: this !< ML SDC method
      integer,                     intent(in) :: l    !< level index
      real(RNP),                   intent(in) :: t    !< start time
      real(RNP),                   intent(in) :: dt   !< time-step size
      type(BoundaryVariable_3D),  intent(in) :: bv_sdc(:,0:)
      !< spacetime boundary values
      class(SpacetimeVariable_3D), intent(in) :: mu_sdc
      !< spacetime bulk viscosity
      class(SpacetimeVariable_3D), intent(in) :: nu_sdc
      !< spacetime shear viscosity
      class(SpacetimeVariable_3D), intent(in) :: u_sdc
      !< spacetime solution
      class(MeshVariable_3D), intent(in) :: u0
      !< initial values
      class(SpacetimeVariable_3D), intent(inout) :: r_sdc
      !< spacetime result

    end subroutine SDC_ApplyOperator

    !---------------------------------------------------------------------------
    ! SDC residual

    module subroutine SDC_GetResidual &
      ( this, l, t, dt, bv_sdc, mu_sdc, nu_sdc, u_sdc, u0, g_sdc, r_sdc )

      class(ML_INS_SDC_Method_3D), intent(in) :: this !< ML SDC method
      integer,                     intent(in) :: l    !< level index
      real(RNP),                   intent(in) :: t    !< start time
      real(RNP),                   intent(in) :: dt   !< time-step size
      type(BoundaryVariable_3D), intent(in) :: bv_sdc(:,0:)
      !< spacetime boundary values
      class(SpacetimeVariable_3D), intent(in) :: mu_sdc
      !< spacetime bulk viscosity
      class(SpacetimeVariable_3D), intent(in) :: nu_sdc
      !< spacetime shear viscosity
      class(SpacetimeVariable_3D), intent(in) :: u_sdc
      !< spacetime solution
      class(MeshVariable_3D), intent(in) :: u0
      !< initial values
      class(SpacetimeVariable_3D), intent(in) :: g_sdc
      !< spacetime FAS RHS
      class(SpacetimeVariable_3D), intent(inout) :: r_sdc
      !< spacetime result

    end subroutine SDC_GetResidual

    !---------------------------------------------------------------------------
    ! SDC initialization

    module subroutine SDC_InitStep         &
      ( this, t, dt, u, u0, u_sdc, f_s_sdc &
      , mu_sdc, nu_sdc, bv_x_sdc, bv_u_sdc )

      class(ML_INS_SDC_Method_3D), intent(in) :: this !< ML SDC method
      real(RNP), intent(in) :: t  !< start time
      real(RNP), intent(in) :: dt !< full time-step size
      class(ML_MeshVariable_3D), intent(in)    :: u  !< physical state
      class(ML_MeshVariable_3D), intent(inout) :: u0 !< initial values
      class(ML_SpacetimeVariable_3D), intent(inout) :: u_sdc
      !< ML spacetime solution
      class(ML_SpacetimeVariable_3D), intent(inout) :: f_s_sdc
      !< ML spacetime source RHS
      class(ML_SpacetimeVariable_3D), intent(inout) :: mu_sdc
      !< ML spacetime bulk viscosity
      class(ML_SpacetimeVariable_3D), intent(inout) :: nu_sdc 
      !< ML spacetime shear viscosity
      class(ML_SpacetimeBoundaryVariable_3D), intent(inout) :: bv_x_sdc 
      !< ML spacetime x boundary values
      class(ML_SpacetimeBoundaryVariable_3D), intent(inout) :: bv_u_sdc 
      !< ML spacetime u boundary values
    end subroutine SDC_InitStep

    !---------------------------------------------------------------------------
    ! SDC finalization

    module subroutine SDC_FinalizeStep(this, u_sdc, u)

      class(ML_INS_SDC_Method_3D), intent(in) :: this !< ML SDC methid
      class(ML_SpacetimeVariable_3D), intent(in) :: u_sdc 
      !< ML spacetime solution
      class(ML_MeshVariable_3D), intent(inout) :: u 
      !< ML physical end state
    end subroutine SDC_FinalizeStep

    !---------------------------------------------------------------------------
    ! MLSDC V-cycle

    module subroutine MG_V_Cycle               &
      ( this, t, dt, mu_sdc, nu_sdc, bv_x_sdc  &
      , bv_u_sdc, f_s_sdc, u0, u_sdc, n_cyc    &
      , n_coarse, n_pre, l_top, post_smooth     )

      class(ML_INS_SDC_Method_3D), intent(in) :: this !< ML SDC method
      real(RNP), intent(in) :: t                      !< start time
      real(RNP), intent(in) :: dt                     !< full time-step size
      class(ML_SpacetimeVariable_3D), intent(inout) :: mu_sdc
      !< ML spacetime bulk viscosity
      class(ML_SpacetimeVariable_3D), intent(inout) :: nu_sdc
      !< ML spacetime shear viscosity
      class(ML_SpacetimeBoundaryVariable_3D), intent(in) :: bv_x_sdc
      !< ML spacetime x boundary values
      class(ML_SpacetimeBoundaryVariable_3D), intent(in) :: bv_u_sdc
      !< ML spacetime u boundary values
      class(ML_SpacetimeVariable_3D), intent(in) :: f_s_sdc
      !< ML spacetime source terms
      class(ML_MeshVariable_3D), intent(in) :: u0
      !< ML initial values
      class(ML_SpacetimeVariable_3D), intent(inout) :: u_sdc
      !< ML spacetime solution
      integer, optional, intent(in) :: n_cyc !< number of V-cycles
      integer, optional, intent(in) :: n_coarse !< number of coarse sweeps
      integer, optional, intent(in) :: n_pre !< number of pre-smoothing sweeps
      integer, optional, intent(in) :: l_top !< finest active level
      logical, optional, intent(in) :: post_smooth
      !< perform the finest-level post-sweep in the final V-cycle

    end subroutine MG_V_Cycle

    !---------------------------------------------------------------------------
    ! MLSDC Start

    module subroutine MG_Start                 &
      ( this, t, dt, mu_sdc, nu_sdc, bv_x_sdc  &
      , bv_u_sdc, f_s_sdc, u0, u_sdc, n_cyc    &
      , n_coarse, n_pre                         )

      class(ML_INS_SDC_Method_3D), intent(in) :: this !< ML SDC method
      real(RNP), intent(in) :: t                      !< start time
      real(RNP), intent(in) :: dt                     !< full time-step size
      class(ML_SpacetimeVariable_3D), intent(inout) :: mu_sdc
      !< ML spacetime bulk viscosity
      class(ML_SpacetimeVariable_3D), intent(inout) :: nu_sdc
      !< ML spacetime shear viscosity
      class(ML_SpacetimeBoundaryVariable_3D), intent(in) :: bv_x_sdc
      !< ML spacetime x boundary values
      class(ML_SpacetimeBoundaryVariable_3D), intent(in) :: bv_u_sdc
      !< ML spacetime u boundary values
      class(ML_SpacetimeVariable_3D), intent(in) :: f_s_sdc
      !< ML spacetime source terms
      class(ML_MeshVariable_3D), intent(in) :: u0
      !< ML initial values
      class(ML_SpacetimeVariable_3D), intent(inout) :: u_sdc
      !< ML spacetime solution
      integer, optional, intent(in) :: n_cyc
      !< number of V-cycles before advancing to next level
      integer, optional, intent(in) :: n_coarse
      !< number of coarse sweeps
      integer, optional, intent(in) :: n_pre
      !< number of pre-smoothing sweeps

    end subroutine MG_Start

  end interface

contains

  !=============================================================================
  ! Type-bound procedures of ML_INS_SDC_Method_3D

  !-----------------------------------------------------------------------------
  !> Constructor of ML_INS_SDC_Method_3D

  function New_ML_INS_SDC_Method_3D &
    (ml_mesh, po_x, problem, opt) result(this)
    class(ML_Mesh_3D), target, intent(in) :: ml_mesh
    integer, intent(in) :: po_x(size(ml_mesh%mesh))
    class(INS_Problem_3D), target, intent(in) :: problem
    class(ML_INS_SDC_Options_3D), intent(in) :: opt
    type(ML_INS_SDC_Method_3D) :: this

    call Init_ML_INS_SDC_Method_3D(this, ml_mesh, po_x, problem, opt)

  end function New_ML_INS_SDC_Method_3D

  !---------------------------------------------------------------------------
  ! Initialization

  module subroutine Init_ML_INS_SDC_Method_3D &
    (this, ml_mesh, po_x, problem, opt)

    class(ML_INS_SDC_Method_3D), intent(inout) :: this
    class(ML_Mesh_3D), target, intent(in) :: ml_mesh
    integer, intent(in) :: po_x(size(ml_mesh%mesh))
    class(INS_Problem_3D), target, intent(in) :: problem
    class(ML_INS_SDC_Options_3D), intent(in) :: opt

    integer :: l, l_top

    ! creating components ....................................................

    this % ml_mesh => ml_mesh
    this % problem => problem

    l_top = size(ml_mesh % mesh)

    !---------------------------------------------------------------------------
    ! multilevel spacetime operators

    !!!!!!!!!!!! CALL CONSTRUCTOR INSTEAD OF INIT?!
    call this % ml_op_u % Init_ML_SpacetimeOperators_3D(       &
         ml_mesh                                               &
       , po_x                                                  &
       , opt % po_t(1:l_top)                                   &
       , opt % ne_t(1:l_top)                                   &
       , 'L '                                                  &
       , opt % nodes_t                                         &
       , opt % fc_smooth                                       )

    if (opt % mixed) then

      allocate(this % ml_op_p)

      !!!!!!!!!!!! CALL CONSTRUCTOR INSTEAD OF INIT?!
      call this % ml_op_p % Init_ML_SpacetimeOperators_3D(     &
           ml_mesh                                             &
         , max(po_x-1,1)                                       &
         , opt % po_t(1:l_top)                                 &
         , opt % ne_t(1:l_top)                                 &
         , 'L '                                                &
         , opt % nodes_t                                       &
         , opt % fc_smooth                                     )

    else

      allocate(this % ml_op_p)
      this % ml_op_p = this % ml_op_u

    end if

    !---------------------------------------------------------------------------
    ! multigrid settings

    this % fc_project = opt % fc_project
    this % dc_bulk    = opt % dc_bulk
    this % transfer_divergence_diagnostics = &
      opt % transfer_divergence_diagnostics

    !---------------------------------------------------------------------------
    ! multilevel pressure solver

    if (opt % ins % pressure_solver == 'MG') then

      if (opt % mixed) then

        this % ml_solver_p =                               &
          ML_DG_EllipticSolver_3D( this % ml_op_p          &
                                 , opt % ml_solver_p )

      else

        this % ml_solver_p =                               &
          ML_DG_EllipticSolver_3D( this % ml_op_u          &
                                 , opt % ml_solver_p )

      end if

    else

      if (allocated(this % ml_solver_p)) then
        deallocate(this % ml_solver_p)
      end if

    end if

    !---------------------------------------------------------------------------
    ! incompressible Navier-Stokes operators

    if (allocated(this % ins_op)) then
      deallocate(this % ins_op)
    end if

    allocate(this % ins_op(l_top))

    do l = 1, l_top

      this % ins_op(l) = INS_Operator_3D(                     &
           opt % ins                                          &
         , this % problem                                     &
         , this % ml_op_u % sem(l)                            &
         , this % ml_op_p % sem(l)                            &
         , this % ml_solver_p                                 &
         , level = l                                          )

    end do

  end subroutine Init_ML_INS_SDC_Method_3D

  !-----------------------------------------------------------------------------
  !> MPI_Bcast for objects of type ML_INS_SDC_Options_3D

  subroutine Bcast_ML_INS_SDC_Options_3D(this, root, comm)
    class(ML_INS_SDC_Options_3D), intent(inout) :: this
    integer,        intent(in) :: root !< rank of broadcast root
    type(MPI_Comm), intent(in) :: comm !< MPI communicator

    call XMPI_Bcast(this % mixed     , root, comm)
    call XMPI_Bcast(this % fc_smooth , root, comm)
    call XMPI_Bcast(this % fc_project, root, comm)
    call XMPI_Bcast(this % dc_bulk   , root, comm)
    call XMPI_Bcast(this % transfer_divergence_diagnostics, root, comm)
    call XMPI_Bcast(this % n_sweeps  , root, comm)

    call this % ml_solver_p % Bcast(root, comm)
    call this % ins         % Bcast(root, comm)

  end subroutine Bcast_ML_INS_SDC_Options_3D

  !=============================================================================

end module ML__INS__SDC__3D
