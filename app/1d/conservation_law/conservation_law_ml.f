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

!> summary:  1D Multilevel SDC method for Conservation Laws
!> author:   Erik Pfister-Hoffmann, Matti Schulze
!> date:     2024/02/22
!===============================================================================

program Conservation_Law_ML
  use Kind_Parameters
  use Constants
  use Execution_Control
  use Error_Estimator
  use Standard_Element_Operators__1D

  use CL__Operator__1D
  use CL__Problem__1D
  use CL__Problem__CNS__Acoustic_Wave__1D
  use CL__Problem__CNS__Front__1D
  use CL__Problem__CNS__Shu_Osher__1D
  use CL__Problem__CNS__Shock_Tube__1D
  use CL__Problem__Convection_Diffusion__Wave_Package__1D
  use CL__Problem__Burgers__Wave_Package__1D
  use CL__Problem__Burgers__Moving_Front__1D

  use CL__Time_Integrator__1D
  use CL__Time_Integrator__Euler__1D
  use CL__Time_Integrator__ISD1__1D
  use CL__SDC__Method__1D
  use CL__SDC__Method__Euler__1D
  use CL__SDC__Method__ISD1__1D
  use CL__MLSDC__1D
  use CL__MLSDC__Level__1D
  use CL__MLSDC__Variable__1D
  use CL__MLSDC__Cascade__1D
  use CL__MLSDC__FMG__1D
  use CL__MLSDC__V_Cycle__1D
  use CL__MLSDC__Check_Adaptivity

  implicit none

  ! declarations: control ......................................................

  character(len=80) :: case_name = 'conservation_law_ml'
  character(len=80) :: case_file

  ! declarations: problem ......................................................

  class(CL_Problem_1D), allocatable :: cl_problem

  character(len=80) :: problem_name = ''
  ! available problems, so far:
  !   - 'convection_diffusion__wave_package'
  !   - 'burgers__wave_package'
  !   - 'burgers__moving_front'
  !   - 'cns__front'

  real(RNP) :: t_start   = 0.00    ! start time
  real(RNP) :: t_end     = 0.01    ! end time
  integer   :: nt_max    = -1      ! maximal time steps
  logical   :: adjust_dt = .false. ! adjust time step to dt = t_end / nt

  namelist/problem_prm/ problem_name, t_start, t_end, nt_max, adjust_dt

  ! declarations: discretization ...............................................

  integer, parameter :: max_n_level = 20 ! upper bound for number of levels

  real(RNP) :: dt_slab     = 0.1 ! thickness of one time slab
  integer   :: n_level     = 2   ! number of space-time levels
  integer   :: n_cycle     = 2   ! number of v-cycles
  integer   :: n_coarse    = 2   ! number of coarse sweeps
  integer   :: n_fmg_cycle = 1   ! cycles per added FMG level
  character :: projection_method = 'I' ! I: interpolation, P: L2 projection
  integer   :: projection_smooth = 0   ! spatial projection smoothing mode
  logical   :: coarse_reset = .true.   ! initialize coarse iterate with Pu_f
  integer   :: fmg_coarse_reset = 2    ! 0: on, 1: off, 2: inherit coarse_reset
  logical :: reset_during_fmg

  namelist/discretization_prm/ dt_slab, n_level, n_cycle, n_coarse       &
                             , n_fmg_cycle, projection_method           &
                             , projection_smooth, coarse_reset, fmg_coarse_reset

  integer :: p_space  (max_n_level) = -1 ! polynomial degree of elements space
  integer :: n_space  (max_n_level) = -1 ! number of elements in space
  integer :: p_time   (max_n_level) = -1 ! polynomial degree of time step
  integer :: n_time   (max_n_level) = -1 ! number of time steps in one slice
  integer :: n_stage_p(max_n_level) =  1 ! number of SI predictor stages

  namelist/discretization_prm/ p_space, n_space, p_time, n_time, n_stage_p

  ! MLSDC
  type(CL_MLSDC_1D)         :: mlsdc
  type(CL_MLSDC_Options_1D) :: mlsdc_opt

  ! time integration -- still needs to be configured
  class(CL_TimeIntegrator_Options_1D), allocatable :: opt_pre
  class(CL_SDC_Options_1D)           , allocatable :: opt_sdc

  integer :: mg_start    = 1
  integer :: time_method = 2
  integer :: sdc_method  = 2

  namelist/time_integration_prm/ mg_start, time_method, sdc_method

  ! to allow for different methods on different levels
  type(CL_TimeIntegrator_Options_Euler_1D) :: opt_pre_euler
  type(CL_TimeIntegrator_Options_ISD1_1D)  :: opt_pre_isd1
  type(CL_SDC_Options_Euler_1D)            :: opt_sdc_euler
  type(CL_SDC_Options_ISD1_1D)             :: opt_sdc_isd1

  namelist/time_integration_prm/ opt_pre_euler, opt_pre_isd1 &
                               , opt_sdc_euler, opt_sdc_isd1

  ! auxiliary variables
  type(CL_MLSDC_Variable_1D)        :: u_h, u_x
  real(RNP)                         :: t_0, t_1, t
  real(RNP)                         :: err_2, err, err_composite
  real(RNP)                         :: err_max, t_run, t_run_0
  logical                           :: exists
  integer                           :: io, stat
  integer                           :: l, nt, i, k, j, m, po, nc, ne, e, p
  type(CheckAdaptivity)             :: adapt
  type(ErrorEstimator)              :: err_est
  type(level_block), allocatable    :: err_embedded(:)
  type(StandardElementOperators_1D) :: seop

  type :: VL_inv_cache
    real(RNP), allocatable :: arr(:,:)
  end type VL_inv_cache

  type(VL_inv_cache), allocatable :: VL_inv(:,:) ! level, direction
  real(RNP) :: err_2_emb, err_2_s, err_2_t

  ! declarations: adaptivity....................................................
  logical   :: glob_rf     = .true.
  logical   :: log_err     = .false.
  logical   :: prnt_dat    = .false.
  logical   :: post_smooth = .true.
  integer   :: pre_sweep   = 1
  real(RNP) :: refine
  real(RNP) :: coarsen
  integer   :: N
  integer   :: decay
  integer   :: err_est_switch ! 1 exact, 2 estimated, 3 Henderson

  namelist/adaptivity_prm/ glob_rf, log_err, prnt_dat, post_smooth &
                         , pre_sweep, refine, coarsen, N, decay, err_est_switch

  character(len=32) :: t_str, l_str
  character(len=128) :: filename

  ! initialization .............................................................

  ! greeting
  write(*,'(/,A)') 'MLSDC DG-SEM for 1D Conservation laws'

  ! identify case
  call get_command_argument(1, case_name, status=stat)
  if (stat /= 0 .or. len_trim(case_name) == 0) then
    call get_command_argument(0, case_name, status=stat)
  end if

  case_file = trim(case_name) // '.prm'
  inquire(file=case_file, exist=exists)
  if (exists) then
    open(newunit=io, file=case_file)
    read(io, nml = problem_prm)
    read(io, nml = discretization_prm)
    read(io, nml = time_integration_prm)
    read(io, nml = adaptivity_prm)
    close(io)
  end if

  if (n_level < 3 .and. mg_start == 3) then
    error stop 'FMG requires at least three levels'
  end if

  ! Preserve historical behaviour unless the FMG reset is explicitly overridden.
  select case(fmg_coarse_reset)
  case(0)
    reset_during_fmg = .true.
  case(1)
    reset_during_fmg = .false.
  case(2)
    reset_during_fmg = coarse_reset
  case default
    error stop 'fmg_coarse_reset must be 0 (on), 1 (off), or 2 (inherit)'
  end select
  write(*,'(A,L1,A,L1)') 'Coarse reset: main V-cycles=', coarse_reset, &
                         ', FMG startup=', reset_during_fmg

  nt = nint((t_end-t_start) / dt_slab)
  if (nt_max >= 0) then
    nt = min(nt, nt_max)
  end if
  if (adjust_dt .and. nt > 0) then
    dt_slab = (t_end - t_start) / nt
  end if

  ! MLSDC options
  mlsdc_opt = CL_MLSDC_Options_1D(n_level)
  mlsdc_opt % projection_method = projection_method
  mlsdc_opt % projection_smooth = projection_smooth
  do l = 1, n_level
    mlsdc_opt % p_space (l) = p_space(l)
    mlsdc_opt % n_space (l) = n_space(l)
    mlsdc_opt % p_time  (l) = p_time(l)
    mlsdc_opt % n_time  (l) = n_time(l)
    if (index(problem_name, 'burgers') == 1) then
      mlsdc_opt % q_conv  (l) = (p_space(l) * 3 + 1) / 2
    elseif (index(problem_name, 'cns') == 1) then
      mlsdc_opt % q_conv  (l) = p_space(l) * 2
    else
      mlsdc_opt % q_conv  (l) = p_space(l)
    end if
    mlsdc_opt % n_stage_p (l) = n_stage_p(l)
  end do
  write(*,*)
  write(*,'(A,99I5)') 'n_level = ', mlsdc_opt % n_level
  write(*,'(A,99I5)') 'p_space = ', mlsdc_opt % p_space
  write(*,'(A,99I5)') 'q_conv  = ', mlsdc_opt % q_conv
  write(*,'(A,99I5)') 'n_space = ', mlsdc_opt % n_space
  write(*,'(A,99I5)') 'p_time  = ', mlsdc_opt % p_time
  write(*,'(A,99I5)') 'n_time  = ', mlsdc_opt % n_time
  write(*,*)

  ! problem
  select case(problem_name)
  case('convection_diffusion__wave_package')
    write(*,'(A)') 'Initializing Convection-Diffusion Wave Package problem'
    allocate(CL_Problem_ConvectionDiffusion_WavePackage_1D :: cl_problem)
  case('burgers__wave_package')
    write(*,'(A)') 'Initializing Burgers Wave Package problem'
    allocate(CL_Problem_Burgers_WavePackage_1D :: cl_problem)
  case('burgers__moving_front')
    write(*,'(A)') 'Initializing Burgers Moving Front problem'
    allocate(CL_Problem_Burgers_MovingFront_1D :: cl_problem)
  case('cns__acoustic_wave')
    write(*,'(A)') 'Initializing CNS acoustic wave problem'
    allocate(CL_Problem_CNS_AcousticWave_1D :: cl_problem)
  case('cns__front')
    write(*,'(A)') 'Initializing CNS diffusing front problem'
    allocate(CL_Problem_CNS_Front_1D :: cl_problem)
  case('cns__shock_tube')
    write(*,'(A)') 'Initializing CNS shock tube problem'
    allocate(CL_Problem_CNS_ShockTube_1D :: cl_problem)
  case('cns__shu_osher')
    write(*,'(A)') 'Initializing CNS Shu-Osher problem'
    allocate(CL_Problem_CNS_ShuOsher_1D :: cl_problem)
  case default
    call Error('Conservation_Law', 'Invalid problem name')
  end select

  call cl_problem % SetProblem(case_name)

  if (.not. cl_problem % HasExactSolution()) then
    write(*,'(A)') 'Warning: no exact solution available. Exact solution and exact error output are omitted.'
  end if

  ! predictor options (ISD1, so far)
  select case(time_method)
  case(1)
    allocate(CL_TimeIntegrator_Options_Euler_1D :: opt_pre)
    opt_pre = opt_pre_euler
  case(2)
    allocate(CL_TimeIntegrator_Options_ISD1_1D :: opt_pre)
    opt_pre = opt_pre_isd1
  end select

  ! SDC options (ISD1 and Euler so far)
  select case(sdc_method)
  case(1)
    allocate(CL_SDC_Options_Euler_1D :: opt_sdc)
    opt_sdc = opt_sdc_euler
  case(2)
    allocate(CL_SDC_Options_ISD1_1D :: opt_sdc)
    opt_sdc = opt_sdc_isd1
  end select

  ! MLSDC data structure
  mlsdc = CL_MLSDC_1D(mlsdc_opt, opt_pre, opt_sdc, cl_problem)

  ! MLSDC variables
  u_h = CL_MLSDC_Variable_1D(mlsdc)
  u_x = CL_MLSDC_Variable_1D(mlsdc)

  ! initialiuation
  t_0 = t_start
  t_1 = t_start + dt_slab

  ! time integration ...........................................................

  write(*,*)
  write(*,'(A)') 'Time integration'
  write(*,'(A)') repeat('=',80)
  write(*,*)

  t = t_0
  k = 1

  ! initial values
  if (cl_problem % HasExactSolution()) then
    do l = 1, n_level
      call GetExactSolution(mlsdc%level(l), t, t+dt_slab, u_x%level(l)%val)
      u_h%level(l)%val(:,:,:,0,1) =  u_x%level(l)%val(:,:,:,0,1)
    end do
  else
    do l = 1, n_level
      call cl_problem % GetInitialValues( &
          mlsdc % level(l) % cl_operator, u_h % level(l) % val(:,:,:,0,1))
      if (cl_problem % limiting_initial) then
        if (cl_problem % limiting_method == 1) then
          call cl_problem % MomentLimiter( &
              mlsdc % level(l) % cl_operator &
            , u_h % level(l) % val(:,:,:,0,1))
        end if
      end if
    end do
  end if

  if (log_err) then
    allocate(VL_inv(n_level,2))
    do l = 1, n_level
      associate( nodes => mlsdc % level(l) % cl_sdc % nodes &
               , po    => mlsdc_opt % p_space(l)            &
               , pt    => mlsdc_opt % p_time(l)             &
               , mt    => mlsdc % level(l) % m_time         )

        po = ubound(u_h % level(l) % val, 1)
        mt = ubound(u_h % level(l) % val, 4)

        allocate(VL_inv(l,1) % arr(0:po,0:po))
        seop = StandardElementOperators_1D(po, 'L')
        call seop % Get_Inverse_Legendre_VDM(VL_inv(l,1) % arr)

        allocate(VL_inv(l,2) % arr(0:pt,0:pt))
        seop = StandardElementOperators_1D(pt, nodes)
        call seop % Get_Inverse_Legendre_VDM(VL_inv(l,2) % arr)

      end associate
    end do
  end if

  call cpu_time(t_run_0)

  do i = 1, nt

    if (cl_problem % HasExactSolution()) then
      do l = 1, n_level
        call GetExactSolution(mlsdc%level(l), t, t+dt_slab, u_x%level(l)%val)
      end do
    end if

    select case(mg_start)

    case(0)

      ! Constant start
      do l = 1, n_level
        do j = 1, mlsdc % level(l) % n_time
        do m = 0, mlsdc % level(l) % m_time
          u_h%level(l)%val(:,:,:,m,j) = u_h%level(l)%val(:,:,:,0,1)
        end do
        end do
      end do

    case(1)

      ! Predictor start
      do l = 1, n_level
      associate( u_h => u_h % level(l) % val )
        call mlsdc%level(l)%ApplyPredictor(dt_slab, t, u_h)
      end associate
      end do

    case(2)

      ! Cascade start
      call CL_MLSDC_Cascade_1d(mlsdc, t, dt_slab, 1, u_h)

    case(3)

      ! FMG start
      call CL_MLSDC_FMG_1D( mlsdc, t, dt_slab, 1, n_fmg_cycle, n_coarse &
                          , post_smooth, u_h, u_x, reset_during_fmg     )

    end select

    call CL_MLSDC_V_Cycle_1D( mlsdc, t, dt_slab, pre_sweep, 1, n_coarse &
                            , n_cycle, u_h, u_x, post_smooth            &
                            , err_embedded=err_embedded                 &
                            , coarse_reset=coarse_reset                 )

    ! update time
    t = t + dt_slab

    if (prnt_dat) then
      ! print data files for every time step
      do l = 1, n_level
        write(t_str, '(F10.3)') t
        write(l_str, '(I10)')   l
        t_str = adjustl(t_str)
        l_str = adjustl(l_str)
        filename = trim(case_name) // '_lvl' // trim(l_str) // '_t' &
                 // trim(t_str) // '.dat'
        open(newunit=io, file=trim(filename))
        associate( u_h => u_h       % level  (l) % val                &
                 , u_x => u_x       % level  (l) % val                &
                 , ne  => mlsdc_opt % n_space(l)                      &
                 , po  => mlsdc_opt % p_space(l)                      &
                 , mt  => mlsdc     % level  (l) % m_time             &
                 , nt  => mlsdc_opt % n_time (l)                      &
                 , act => mlsdc % level(l) % cl_operator % activity   &
                 , ref => mlsdc % level(l) % cl_operator % refinement )
          if (cl_problem % HasExactSolution()) then
            write(io,'(A)') '# x, activity, u, u_ex, err'
          else
            write(io,'(A)') '# x, activity, u'
          end if
          do e = 1, ne
          do p = 0, po
            if (cl_problem % HasExactSolution()) then
              write(io,'(1(ES17.9E3,1X),I10,1X,99(ES17.9E3,1X))') &
                  mlsdc % level(l) % cl_operator % x(p,e)         &
                , merge(ref(e), act(e), l == 1)                   &
                , u_h(p,e,:,mt,nt), u_x(p,e,:,mt,nt)              &
                , u_h(p,e,:,mt,nt) - u_x(p,e,:,mt,nt)
            else
              write(io,'(1(ES17.9E3,1X),I10,1X,99(ES17.9E3,1X))') &
                  mlsdc % level(l) % cl_operator % x(p,e)         &
                , merge(ref(e), act(e), l == 1), u_h(p,e,:,mt,nt)
            end if
          end do
          end do
        end associate
        close(io)
      end do
    end if

    if (log_err) then
      do l = 1, n_level
        write(t_str, '(F10.3)') t
        write(l_str, '(I10)')   l
        t_str = adjustl(t_str)
        l_str = adjustl(l_str)
        filename = trim(case_name) // '_lvl' // trim(l_str) // '_t' &
                 // trim(t_str) // '_err.dat'
        open(newunit=io, file=trim(filename))

        associate( u_h      => u_h % level(l) % val                   &
                 , ne       => mlsdc_opt % n_space(l)                 &
                 , po       => mlsdc_opt % p_space(l)                 &
                 , pt       => mlsdc_opt % p_time(l)                  &
                 , mt       => mlsdc % level(l) % m_time              &
                 , nt       => mlsdc_opt % n_time(l)                  &
                 , Me       => mlsdc % level(l) % cl_operator % Me    &
                 , dx       => mlsdc % level(l) % cl_operator % dx    &
                 , nodes    => mlsdc % level(l) % cl_sdc % nodes      &
                 , VL_inv_s => VL_inv(l,1) % arr                      &
                 , VL_inv_t => VL_inv(l,2) % arr                      )

          write(io,*) '# ne, err_est'
          do e = 1, ne
            call err_est % Error_Est_1D( u_h(:,e,1,mt,nt), N, decay    &
                                       ,.true., .false., 'L', VL_inv_s )
            err_2_s = sqrt(dx / 2) * err_est % err_est

            err_2_t = 0
            do p = 0, po
              if (nodes == 'RR') then
                call err_est % Error_Est_1D( u_h(p,e,1,1:mt,nt), N, decay     &
                                           , .false., .true., nodes, VL_inv_t )
              else
                call err_est % Error_Est_1D( u_h(p,e,1,0:pt,nt), N, decay     &
                                           , .false., .true., nodes, VL_inv_t )
              end if
              err_2_t = err_2_t + Me(p) * err_est % err_est**2
            end do
            err_2_t = sqrt(err_2_t)

            err_2_emb = 0
            do p = 0, po
              err_2_emb = err_2_emb + Me(p) * err_embedded(l) % u(p,e,1)**2
            end do
            err_2_t = max(err_2_t, sqrt(err_2_emb))

            err_2 = sqrt(err_2_s**2 + err_2_t**2)
            write(io,*) e, err_2
          end do

        end associate
        close(io)
      end do
    end if

    do l = 1, n_level
      mlsdc % level(l) % cl_operator % spawned = 0
    end do


    if (.not. glob_rf) then
      if (i < nt) then
        call adapt % Check_Adaptivity( mlsdc, mlsdc_opt, refine    &
                                     , coarsen, N, decay            &
                                     , dt_slab, u_h , u_x           &
                                     , err_est_switch, err_embedded &
                                     , initial_selection=(i == 1) )
      end if
    end if
    ! spread initial condition to the remaining collocation nodes
    if (i < nt) then
      do l = 1, n_level
        associate( u_h => u_h   % level(l) % val    &
                 , mt  => mlsdc % level(l) % m_time )

          do m = 0, mt
          do j = 1, n_time(l)
            u_h(:,:,:,m ,j) = u_h(:,:,:,mt,n_time(l))
          end do
          end do

        end associate
      end do
    end if

    if (10 * (t - t_0) >= k * (t_end - t_start)) then
      write(*,'(2X,I3,"%")') 10 * k
      k = k + 1
    end if

  end do

  call cpu_time(t_run)

  ! evaluation and output of results ...........................................

  write(*,'(2X,A,99(ES12.5,1X))') 't_run  =', t_run - t_run_0

  if (cl_problem % HasExactSolution()) then
    err_composite = 0
    do l = n_level, 1, -1
      associate( u_h => u_h       % level  (l) % val              &
               , u_x => u_x       % level  (l) % val              &
               , ne  => mlsdc_opt % n_space(l)                    &
               , po  => mlsdc_opt % p_space(l)                    &
               , mt  => mlsdc     % level  (l) % m_time           &
               , nt  => mlsdc_opt % n_time (l)                    &
               , Me  => mlsdc     % level  (l) % cl_operator % Me &
               , nc  => mlsdc     % level  (l) % cl_problem  % nc &
               , act => mlsdc     % level  (l) % cl_operator % activity &
               , ref => mlsdc     % level  (l) % cl_operator % refinement)

        ! exact solution at the final time
        call GetExactSolution(mlsdc%level(l), t-dt_slab, t, u_x)

        err_2 = 0
        do k = 1, ne
        do i = 0, po
          if(act(k)>0) then
            err   = u_h(i, k, 1, mt, nt) - u_x(i, k, 1, mt, nt)
            err_2 = err_2 + Me(i) * err**2
            if (l == n_level .or. ref(k) <= 0) &
              err_composite = err_composite + Me(i) * err**2
          end if
        end do
        end do

        write(*,'(2X,A,I3,A,ES10.3)') &
            'Error on level ', l, ': err_2 =', sqrt(err_2)

      end associate
    end do

    write(*,'(2X,A,ES22.14)') 'Composite component 1 L2 error = ', sqrt(err_composite)
  end if

contains

  !---------------------------------------------------------------------------
  !> Gets the exact solution of for a given mesh level

  subroutine GetExactSolution(level, t_0, t_1, u)
    class(CL_MLSDC_Level_1D), intent(in)  :: level !< space-time level
    real(RNP),                intent(in)  :: t_0   !< initial time
    real(RNP),                intent(in)  :: t_1   !< final time
    real(RNP), contiguous,    intent(out) :: u(0:,:,:,0:,:)

    real(RNP), allocatable :: t(:)
    real(RNP) :: dt
    integer   :: nt, mt
    integer   :: i, j

    mt = ubound(u,4)
    nt = ubound(u,5)
    dt = (t_1 - t_0) / nt

    allocate(t(0:mt))

    associate( cl_problem  => level % cl_problem  &
             , cl_operator => level % cl_operator &
             , cl_sdc      => level % cl_sdc      )

      do j = 1, nt
        t(0:) = cl_sdc % SubintervalPoints(t_0 + (j-1)*dt, dt)
        do i = 0, mt
          call cl_problem % GetExactSolution(cl_operator, t(i), u(:,:,:,i,j))
        end do
      end do

    end associate

  end subroutine GetExactSolution

  !=============================================================================

end program Conservation_Law_ML
