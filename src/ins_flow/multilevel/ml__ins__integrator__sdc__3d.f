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
!> date:     2026/05/18
!===============================================================================

module ML__INS__Integrator__SDC__3D

  use Kind_Parameters, only: RNP
  use XMPI
  use Execution_Control

  use INS__Problem__3D
  use ML__Mesh_Variable__3D
  use ML__Boundary_Variable__3D
  use ML__Spacetime_Boundary_Variable__3D
  use ML__Spacetime_Variable__3D

  use ML__INS__Integrator__3D
  use ML__INS__SDC__3D

  implicit none
  private

  public :: ML_INS_Integrator_SDC_3D
  public :: ML_INS_Integrator_SDC_Options_3D

  integer, parameter :: max_n_level = 20

  !=============================================================================
  !> Type providing MLSDC solvers for 3D incompressible flows

  type, extends(ML_INS_Integrator_3D) :: ML_INS_Integrator_SDC_3D

    !---------------------------------------------------------------------------
    ! SDC-specific data

    type(ML_INS_SDC_Method_3D), pointer :: ml_sdc => null()
      !< multilevel SDC method

    integer :: n_cyc = 1
      !< number of MLSDC V-cycles per time step

    integer :: n_coarse = 2
      !< number of coarse sweeps

    integer :: n_pre = 1
      !< number of pre-smoothing sweeps

    logical :: post_smooth = .true.
      !< perform the finest-level post-sweep in the final V-cycle

  contains

    procedure :: Init => Init_ML_INS_Integrator_SDC_3D
    procedure :: TimeStep

  end type ML_INS_Integrator_SDC_3D

  !-----------------------------------------------------------------------------
  ! constructor

  interface ML_INS_Integrator_SDC_3D
    module procedure New_ML_INS_Integrator_SDC_3D
  end interface

  !=============================================================================
  !> Type for providing MLSDC time-integrator options

  type, extends(ML_INS_IntegratorOptions_3D) :: &
    ML_INS_Integrator_SDC_Options_3D

    integer :: n_cyc = 1
    !< number of MLSDC V-cycles per time step
    integer :: n_coarse = 2
    !< number of coarse sweeps
    integer :: n_pre = 1
    !< number of pre-smoothing sweeps
    logical :: post_smooth = .true.
    !< perform the finest-level post-sweep in the final V-cycle

    ! spacetime discretization input buffers ...................................

    integer :: po_t(max_n_level) = -1
      !< temporal polynomial order per level

    integer :: ne_t(max_n_level) = -1
      !< number of time elements per level

    character(2) :: nodes_t = 'RR'
      !< temporal quadrature nodes

    ! MLSDC solver options .....................................................

    type(ML_INS_SDC_Options_3D) :: sdc
      !< MLSDC discretization and solver options

  contains

    procedure :: Bcast => Bcast_ML_INS_Integrator_SDC_Options_3D

  end type ML_INS_Integrator_SDC_Options_3D

contains

  !=============================================================================
  ! ML_INS_Integrator_SDC_3D: type-bound procedures

  !-----------------------------------------------------------------------------
  !> Constructor for objects of type ML_INS_Integrator_SDC_3D

  function New_ML_INS_Integrator_SDC_3D(problem, ml_sdc, opt) result(this)

    class(INS_Problem_3D),                   intent(in), target :: problem
    type(ML_INS_SDC_Method_3D),              intent(in), target :: ml_sdc
    class(ML_INS_Integrator_SDC_Options_3D), intent(in)         :: opt

    type(ML_INS_Integrator_SDC_3D) :: this

    call this % Init(problem, ml_sdc, opt)

  end function New_ML_INS_Integrator_SDC_3D

  !-----------------------------------------------------------------------------
  !> Initialization of a ML_INS_Integrator_SDC_3D object

  subroutine Init_ML_INS_Integrator_SDC_3D(this, problem, ml_sdc, opt)

    class(ML_INS_Integrator_SDC_3D),         intent(inout) :: this
    class(INS_Problem_3D),           target, intent(in)    :: problem
    type(ML_INS_SDC_Method_3D),      target, intent(in)    :: ml_sdc
    class(ML_INS_Integrator_SDC_Options_3D), intent(in)    :: opt

    !---------------------------------------------------------------------------
    ! initialize inherited base-class data manually
    !
    ! We do NOT call Init_ML_INS_Integrator_3D because MLSDC does not use
    ! ML_INS_Operator_3D.

    this % problem => problem

    !---------------------------------------------------------------------------
    ! initialize SDC-specific data

    this % ml_sdc => ml_sdc

    if (problem % nc /= 4) then
      call Error('Init_ML_INS_Integrator_SDC_3D', &
                 'MLSDC requires exactly four INS components')
    end if
    if (opt % n_cyc < 0) then
      call Error('Init_ML_INS_Integrator_SDC_3D', &
                 'n_cyc must be non-negative')
    end if
    if (opt % n_coarse < 0) then
      call Error('Init_ML_INS_Integrator_SDC_3D', &
                 'n_coarse must be non-negative')
    end if
    if (opt % n_pre < 0) then
      call Error('Init_ML_INS_Integrator_SDC_3D', &
                 'n_pre must be non-negative')
    end if

    this % n_cyc    = opt % n_cyc
    this % n_coarse = opt % n_coarse
    this % n_pre    = opt % n_pre
    this % post_smooth = opt % post_smooth

  end subroutine Init_ML_INS_Integrator_SDC_3D

  !-----------------------------------------------------------------------------
  !> Execution of a multilevel SDC time step

subroutine TimeStep(this, t, dt, mu, nu, u, first, last)

  use mpi

  class(ML_INS_Integrator_SDC_3D), intent(inout) :: this
  real(RNP),                 intent(inout) :: t
  real(RNP),                 intent(in)    :: dt
  class(ML_MeshVariable_3D), intent(inout) :: mu
  class(ML_MeshVariable_3D), intent(inout) :: nu
  class(ML_MeshVariable_3D), intent(inout) :: u
  logical,         optional, intent(in)    :: first
  logical,         optional, intent(in)    :: last

  ! internal variables .......................................................

  type(ML_MeshVariable_3D), allocatable, save :: u0
  type(ML_SpacetimeVariable_3D), allocatable, save :: u_sdc
  type(ML_SpacetimeVariable_3D), allocatable, save :: f_s_sdc
  type(ML_SpacetimeVariable_3D), allocatable, save :: mu_sdc
  type(ML_SpacetimeVariable_3D), allocatable, save :: nu_sdc

  type(ML_SpacetimeBoundaryVariable_3D), allocatable, save :: bv_x_sdc
  type(ML_SpacetimeBoundaryVariable_3D), allocatable, save :: bv_u_sdc

  real(RNP) :: t_begin
  real(RNP) :: t0

  real(RNP) :: time_alloc
  real(RNP) :: time_init
  real(RNP) :: time_start
  real(RNP) :: time_vcycle
  real(RNP) :: time_finalize
  real(RNP) :: time_total

  integer :: ierr
  integer :: rank

  call MPI_Comm_rank(MPI_COMM_WORLD, rank, ierr)

  time_alloc    = 0.0_RNP
  time_init     = 0.0_RNP
  time_start    = 0.0_RNP
  time_vcycle   = 0.0_RNP
  time_finalize = 0.0_RNP

  t_begin = MPI_Wtime()

  associate(ml_sdc => this % ml_sdc)

    ! initialization .........................................................

    if (present(first)) then
      if (first) then
        if (allocated( u0       )) deallocate( u0       )
        if (allocated( u_sdc    )) deallocate( u_sdc    )
        if (allocated( f_s_sdc  )) deallocate( f_s_sdc  )
        if (allocated( mu_sdc   )) deallocate( mu_sdc   )
        if (allocated( nu_sdc   )) deallocate( nu_sdc   )
        if (allocated( bv_x_sdc )) deallocate( bv_x_sdc )
        if (allocated( bv_u_sdc )) deallocate( bv_u_sdc )
      end if
    end if

    if (.not. allocated(u_sdc)) then

      t0 = MPI_Wtime()

      allocate(u_sdc, u0, f_s_sdc, mu_sdc, nu_sdc, bv_x_sdc, bv_u_sdc)

      call u0       % Init( ml_sdc % ml_op_u, nc = ml_sdc % problem % nc )
      call u_sdc    % Init( ml_sdc % ml_op_u, nc = ml_sdc % problem % nc )
      call f_s_sdc  % Init( ml_sdc % ml_op_u, nc = ml_sdc % problem % nc )
      call mu_sdc   % Init( ml_sdc % ml_op_u, nc = 1                     )
      call nu_sdc   % Init( ml_sdc % ml_op_u, nc = 1                     )
      call bv_x_sdc % Init( ml_sdc % ml_op_u, nc = 3                     )
      call bv_u_sdc % Init( ml_sdc % ml_op_u, nc = ml_sdc % problem % nc )

      time_alloc = MPI_Wtime() - t0

    end if

    ! preparation ...........................................................

    t0 = MPI_Wtime()

    call ml_sdc % SDC_InitStep( t, dt, u, u0, u_sdc, f_s_sdc       &
                              , mu_sdc, nu_sdc, bv_x_sdc, bv_u_sdc )

    time_init = MPI_Wtime() - t0

    ! MLSDC start ...........................................................

    t0 = MPI_Wtime()

    call ml_sdc % MG_Start( t        = t                              &
                          , dt       = dt                             &
                          , mu_sdc   = mu_sdc                         &
                          , nu_sdc   = nu_sdc                         &
                          , bv_x_sdc = bv_x_sdc                       &
                          , bv_u_sdc = bv_u_sdc                       &
                          , f_s_sdc  = f_s_sdc                        &
                          , u0       = u0                             &
                          , u_sdc    = u_sdc                          &
                          , n_cyc    = this % n_cyc                   &
                          , n_coarse = this % n_coarse                &
                          , n_pre    = this % n_pre                   )

    time_start = MPI_Wtime() - t0

    ! MLSDC solver ..........................................................

    t0 = MPI_Wtime()

    call ml_sdc % MG_V_Cycle( t        = t                              &
                            , dt       = dt                             &
                            , mu_sdc   = mu_sdc                         &
                            , nu_sdc   = nu_sdc                         &
                            , bv_x_sdc = bv_x_sdc                       &
                            , bv_u_sdc = bv_u_sdc                       &
                            , f_s_sdc  = f_s_sdc                        &
                            , u0       = u0                             &
                            , u_sdc    = u_sdc                          &
                            , n_coarse = this % n_coarse                &
                            , n_pre    = this % n_pre                   &
                            , n_cyc    = this % n_cyc                   &
                            , post_smooth = this % post_smooth          )

    time_vcycle = MPI_Wtime() - t0

    ! completion ............................................................

    t0 = MPI_Wtime()

    call ml_sdc % SDC_FinalizeStep( u_sdc, u )

    time_finalize = MPI_Wtime() - t0

    !$omp master
    t = t + dt
    !$omp end master

    ! timing report .........................................................

    time_total = MPI_Wtime() - t_begin

!    if (rank == 0) then
!      write(*,'(/,A)')      '========== TimeStep Profile =========='
!      write(*,'(A,F12.6,A)') 'Allocate/Init    : ', time_alloc   , ' s'
!      write(*,'(A,F12.6,A)') 'SDC_InitStep     : ', time_init    , ' s'
!      write(*,'(A,F12.6,A)') 'MG_Start         : ', time_start   , ' s'
!      write(*,'(A,F12.6,A)') 'MG_V_Cycle       : ', time_vcycle  , ' s'
!      write(*,'(A,F12.6,A)') 'SDC_FinalizeStep : ', time_finalize, ' s'
!      write(*,'(A,F12.6,A)') 'TOTAL            : ', time_total   , ' s'
!      write(*,'(A)')         '======================================'
!    end if

    ! cleanup ................................................................

    !$omp master
    if (present(last)) then
      if (last) then
        deallocate(u_sdc, u0, f_s_sdc, mu_sdc, nu_sdc, bv_x_sdc, bv_u_sdc)
      end if
    end if
    !$omp end master

  end associate

end subroutine TimeStep

  !=============================================================================
  ! ML_INS_Integrator_SDC_Options_3D: type-bound procedures

  !-----------------------------------------------------------------------------
  !> MPI broadcasting of MLSDC integrator options

  subroutine Bcast_ML_INS_Integrator_SDC_Options_3D(this, root, comm)

    class(ML_INS_Integrator_SDC_Options_3D), intent(inout) :: this
    integer,        intent(in) :: root
    type(MPI_Comm), intent(in) :: comm

    call MPI_Bcast(this % n_cyc, 1, MPI_INTEGER, root, comm)
    call MPI_Bcast(this % n_coarse, 1, MPI_INTEGER, root, comm)
    call MPI_Bcast(this % n_pre, 1, MPI_INTEGER, root, comm)
    call MPI_Bcast(this % post_smooth, 1, MPI_LOGICAL, root, comm)
    call MPI_Bcast(this % po_t, max_n_level, MPI_INTEGER, root, comm)
    call MPI_Bcast(this % ne_t, max_n_level, MPI_INTEGER, root, comm)
    call MPI_Bcast(this % nodes_t, len(this % nodes_t), MPI_CHARACTER, root, comm)
    call this % sdc % Bcast(root, comm)

  end subroutine Bcast_ML_INS_Integrator_SDC_Options_3D

  !=============================================================================

end module ML__INS__Integrator__SDC__3D
