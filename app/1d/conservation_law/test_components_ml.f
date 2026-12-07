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
!> summary:  Component tests for the MLSDC method
!> author:   Joerg Stiller, Erik Pfister-Hoffmann
!> date:     2024/01/22
!===============================================================================

program Test_Components_MLSDC
  use Kind_Parameters
  use Constants
  use Execution_Control

  use CL__Operator__1D
  use CL__Problem__1D
  use CL__Problem__Convection_Diffusion__Wave_Package__1D
  use CL__Problem__Burgers__Wave_Package__1D
  use CL__Problem__Burgers__Moving_Front__1D

  use CL__Time_Integrator__1D
  use CL__Time_Integrator__Euler__1D
  use CL__Time_Integrator__ISD1__1D
  use CL__SDC__Method__1D
  use CL__SDC__Method__ISD1__1D
  use CL__SDC__Method__Euler__1D
  use CL__MLSDC__1D
  use CL__MLSDC__Level__1D
  use CL__MLSDC__Variable__1D
  use CL__MLSDC__Cascade__1D
  use CL__MLSDC__FMG__1D
  use CL__MLSDC__V_Cycle__1D

  use Export_VTK_Spacetime_Data__1D
  use Error_Estimator, only: ErrorEstimator
  use Standard_Element_Operators__1D, only: StandardElementOperators_1D

  implicit none

  ! declarations: control ......................................................

  character(len=80) :: case_name = 'test_components_ml'
  character(len=80) :: case_file

  ! declarations: problem ......................................................

  class(CL_Problem_1D), allocatable :: cl_problem

  character(len=80) :: problem_name = ''
  ! available problems, so far:
  !   - 'convection_diffusion__wave_package'
  !   - 'burgers__wave_package'
  !   - 'burgers__moving_front'

  real(RNP) :: t_start = 0.00 ! start time
  real(RNP) :: t_end   = 0.01 ! end time

  namelist/problem_prm/ problem_name, t_start, t_end

  ! declarations: discretization ...............................................

  integer, parameter :: max_n_level = 20 ! upper bound for number of levels

  real(RNP) :: dt_slab  = 0.01  ! thickness of one time slab
  integer   :: n_level  = 2     ! number of space-time levels
  integer   :: n_cycle  = 2     ! number of v-cycles
  integer   :: n_coarse = 2     ! number of coarse sweeps
  integer   :: n_fmg_cycle = 1  ! cycles per added FMG level
  character :: projection_method = 'I' ! I: interpolation, P: L2 projection
  integer   :: projection_smooth = 0   ! spatial projection smoothing mode
  logical   :: coarse_reset = .true.   ! initialize coarse iterate with Pu_f

  namelist/discretization_prm/ dt_slab, n_level, n_cycle, n_coarse       &
                              , n_fmg_cycle, projection_method           &
                              , projection_smooth, coarse_reset

  integer :: p_space (max_n_level) = -1 ! polynomial degree of elements space
  integer :: n_space (max_n_level) = -1 ! number of elements in space
  integer :: p_time  (max_n_level) = -1 ! polynomial degree of time step
  integer :: n_time  (max_n_level) = -1 ! number of time steps in one slice
  integer :: n_sweep (max_n_level) = -1 ! number of SDC sweeps corrector
  integer :: n_stage_p (max_n_level) = -1 ! number of SI predictor stages
  ! for tests if different settings on different levels make a difference
  integer :: imex_mode (max_n_level) = -1
  integer :: diffusion_method_p (max_n_level) = -1
  integer :: diffusion_i_max_p (max_n_level) = -1
  integer :: diffusion_start (max_n_level) = -1
  integer :: diffusion_method_s (max_n_level) = -1
  integer :: diffusion_i_max_s (max_n_level) = -1

  namelist/discretization_prm/ p_space, n_space, p_time, n_time      &
                               , n_sweep, n_stage_p, imex_mode       &
                               , diffusion_method_p                 &
                               , diffusion_i_max_p, diffusion_start &
                               , diffusion_method_s                 &
                               , diffusion_i_max_s

  ! time integration -- still needs to be configured
  class(CL_TimeIntegrator_Options_1D), allocatable :: opt_pre
  class(CL_SDC_Options_1D)           , allocatable :: opt_sdc

  integer :: mg_start   = 1
  integer :: sdc_method = 2

  namelist/time_integration_prm/ mg_start, sdc_method

  type(CL_SDC_Options_Euler_1D) :: opt_sdc_euler
  type(CL_SDC_Options_ISD1_1D)  :: opt_sdc_isd1

  namelist/time_integration_prm/ opt_sdc_euler, opt_sdc_isd1

  ! component testing
  integer :: projection_switch    ! switch for projection test
  integer :: interpolation_switch ! switch for interpolation test
  integer :: residual_switch      ! switch for collocation residual test
  integer :: restriction_switch   ! switch for restriction test
  integer :: predictor_switch     ! switch for predictor test
  integer :: corrector_switch     ! switch for corrector test
  integer :: vcycle_switch        ! switch for v cycle
  real(RNP) :: pf = 10 ! order of filtering

  namelist/component_testing_prm/ projection_switch, interpolation_switch, &
                                  residual_switch, restriction_switch,     &
                                  predictor_switch, corrector_switch,      &
                                  vcycle_switch, pf

  ! error-estimator study
  logical :: estimate_errors   = .false. !< enable estimator test
  integer :: n_fit             = 4       !< number of fitted temporal modes
  integer :: estimator_element = 16      !< spatial element used for the test

  logical :: fit_amplitudes = .false. !< exponential fit; default: weighted squares

  namelist/estimator_study_prm/ estimate_errors, n_fit, estimator_element, &
                               fit_amplitudes

  ! MLSDC
  type(CL_MLSDC_1D)          :: mlsdc
  type(CL_MLSDC_Options_1D)  :: mlsdc_opt

  type(CL_MLSDC_Variable_1D)     :: u_h, u_x
  real(RNP)                      :: t_0, t_1, dt
  real(RNP)                      :: err_max, r_max, err, err_2
  logical                        :: exists
  integer                        :: io, stat
  integer                        :: l, i, j, k, c, m, n, e
  character(len=80)              :: filename
  real(RNP), allocatable         :: t_ges(:,:)
  real(RNP), allocatable         :: s(:,:,:,:,:)
  real(RNP), allocatable         :: u_hf(:,:,:,:,:)
  real(RNP), allocatable         :: r_f(:,:,:,:,:)
  real(RNP), allocatable         :: r_c(:,:,:,:,:)
  real(RNP), allocatable         :: r_fc(:,:,:,:,:)
  real(RNP), allocatable         :: v(:,:,:,:,:)
  real(RNP), allocatable         :: g(:,:,:,:,:)
  character(len=20), allocatable :: sname(:)
  real(RNP)                      :: dt_f, int_f, int_c
  real(RNP)                      :: t_run, t_run_0
  real(RNP), allocatable :: Q_ad(:,:) ! filtering operator

  ! initialization .............................................................

  ! greeting
  write(*,'(/,A)') 'MLSDC Component Testprogram'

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
    read(io, nml = component_testing_prm)
    ! optional error-estimator study
    rewind(io)
    read(io, nml = estimator_study_prm, iostat = stat)
    if (stat > 0) error stop 'invalid estimator_study_prm'
    close(io)
  end if

  if (estimate_errors) then
    if (n_level /= 1 .or. n_time(1) /= 1 .or. corrector_switch <= 0) then
      error stop 'estimator study requires n_level=1, n_time=1, corrector_switch>0'
    end if
    if (estimator_element < 1 .or. estimator_element > n_space(1)) then
      error stop 'estimator_element is outside the spatial mesh'
    end if
    if (n_fit < 2 .or. n_fit > p_time(1) + 1 .or. p_space(1) < 3) then
      error stop 'estimator study requires 2 <= N_fit <= p_time+1 and p_space >= 3'
    end if
    if (n_sweep(1) < 1) error stop 'estimator study requires at least one sweep'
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
    mlsdc_opt % q_conv  (l) = (p_space(l) * 3 + 1) / 2
    mlsdc_opt % n_stage_p (l) = n_stage_p(l)
    mlsdc_opt % imex_mode (l) = imex_mode(l)
    mlsdc_opt % diffusion_method_p (l) = diffusion_method_p(l)
    mlsdc_opt % diffusion_i_max_p (l)  = diffusion_i_max_p(l)
    mlsdc_opt % diffusion_start (l)    = diffusion_start(l)
    mlsdc_opt % diffusion_method_s (l) = diffusion_method_s(l)
    mlsdc_opt % diffusion_i_max_s (l)  = diffusion_i_max_s(l)
  end do
  write(*,*)
  write(*,'(A,99I5)') 'n_level = ', mlsdc_opt % n_level
  write(*,'(A,99I5)') 'p_space = ', mlsdc_opt % p_space
  write(*,'(A,99I5)') 'q_conv  = ', mlsdc_opt % q_conv
  write(*,'(A,99I5)') 'n_space = ', mlsdc_opt % n_space
  write(*,'(A,99I5)') 'p_time  = ', mlsdc_opt % p_time
  write(*,'(A,99I5)') 'n_time  = ', mlsdc_opt % n_time
  write(*,'(A,99I5)') 'n_sweep = ', n_sweep(1:n_level)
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
  case default
    call Error('Conservation_Law', 'Invalid problem name')
  end select

  call cl_problem % SetProblem(case_name)

  ! predictor options (ISD1, so far)
  allocate(CL_TimeIntegrator_Options_ISD1_1D :: opt_pre)
  opt_pre % imex_mode        =   1
  opt_pre % diffusion_method =   4
  opt_pre % diffusion_i_max  = 100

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

  ! testing of the components ..................................................

  t_0 = t_start
  t_1 = t_start + dt_slab

  ! set to exact solution
  do l = 1, n_level
    call GetExactSolution(mlsdc%level(l), t_0, t_1, u_h % level(l)%val)
    call GetExactSolution(mlsdc%level(l), t_0, t_1, u_x % level(l)%val)
  end do

  ! fine-to-coarse projection test .............................................

  if (projection_switch > 0) then

    write(*,'(/,A)') 'fine-to-coarse projection test'

    do l = n_level, 2, -1
      associate( u_xf      => u_x       % level  (l  ) % val    &
               , u_hc      => u_h       % level  (l-1) % val    &
               , u_xc      => u_x       % level  (l-1) % val    &
               , m_time_c  => mlsdc     % level  (l-1) % m_time &
               , n_space_c => mlsdc_opt % n_space(l-1)          &
               , p_space_c => mlsdc_opt % p_space(l-1)          &
               , n_time_c  => mlsdc_opt % n_time (l-1)          )

        call mlsdc % level(l) % Project_FC(u_xf, u_hc)

        !! filtering
        !allocate(Q_ad(0:p_space_c, 0:p_space_c))
        !call mlsdc % level(l-1) % cl_operator % eop &
        !    % Get_Legendre_CosFilter(12, Q_ad)
        !do n = 1, n_time_c
        !do m = 0, m_time_c
        !do e = 1, n_space_c
        !  u_hc(:,e,1,m,n) = matmul(Q_ad, u_hc(:,e,1,m,n))
        !end do
        !end do
        !end do
        !deallocate(Q_ad)

        err_max = maxval(abs( u_hc(:,:,:,m_time_c,n_time_c) &
                               - u_xc(:,:,:,m_time_c,n_time_c)))
        write(*,'(2X,2(A,I3),A,ES10.3)') &
            'level', l, ' to', l-1, ': err_max =', err_max

        if (projection_switch > 1) then ! visualization

          allocate(t_ges(0:m_time_c, 1:n_time_c))
          call mlsdc % level(l-1) % GetTimeMesh(t_0, t_1, t_ges)
          call Pack_SpacetimeData(u=u_hc, s=s, uname=['u_hc'], sname=sname)
          call Pack_SpacetimeData(u=u_xc, s=s, uname=['u_xc'], sname=sname)
          call Pack_SpacetimeData( &
              u=u_hc-u_xc, s=s, uname=['error'], sname=sname)

          write(filename, '(A,A,I0)') &
              trim(problem_name), '__fc_projection_to_level_',l-1

          call ExportVTK_SpacetimeData( x     = mlsdc%level(l-1)%cl_operator%x &
                                      , t     = t_ges                          &
                                      , s     = s                              &
                                      , sname = sname                          &
                                      , file  = trim(adjustl(filename))        )
          deallocate(t_ges, s, sname)

        end if

      end associate
    end do

  end if

  ! coarse-to-fine interpolation test ..........................................

  if (interpolation_switch > 0) then

    write(*,'(/,A)') 'coarse-to-fine interpolation test'

    do l = 1, n_level
      call GetExactSolution(mlsdc%level(l), t_0, t_1, u_x % level(l)%val)
    end do

    do l = 1, n_level - 1
      associate( u_xc     => u_x   % level(l  ) % val     &
               , u_hf     => u_h   % level(l+1) % val     &
               , u_xf     => u_x   % level(l+1) % val     &
               , m_time_f => mlsdc % level(l+1) % m_time  &
               , n_time_f => mlsdc % level(l+1) % n_time  &
               , p_space_f=> mlsdc % level(l+1) % p_space &
               , n_space_f=> mlsdc % level(l+1) % n_space )

        call mlsdc % level(l) % Interpolate_CF(u_xc, u_hf, complete=.true.)

        err_max = maxval(abs( u_hf(:,:,:,m_time_f,n_time_f) &
                               - u_xf(:,:,:,m_time_f,n_time_f)))
        write(*,'(2X,2(A,I3),A,ES10.3)') &
            'level', l, ' to', l+1, ': err_max =', err_max

        if (interpolation_switch > 1) then ! visualization

          allocate(t_ges(0:m_time_f, 1:n_time_f))

          if (l == 1) then
            open(newunit=io, file='interpolation_error_l1_l2.dat')
            write(io,'(A)') '# ne, p, err, x, u_hf, u_xf'
            do k = 1, n_space_f
            do i = 0, p_space_f
              err = u_hf(i,k,1,m_time_f,n_time_f) &
                  - u_xf(i,k,1,m_time_f,n_time_f)
              write(io,'(2(I10,1X),4(ES18.9E3,1X))') &
                  k, i, err, mlsdc % level(l+1) % cl_operator % x(i,k) &
                , u_hf(i,k,1,m_time_f,n_time_f)                       &
                , u_xf(i,k,1,m_time_f,n_time_f)
            end do
            end do
            close(io)
          end if

          call mlsdc % level(l+1) % GetTimeMesh(t_0, t_1, t_ges)
          call Pack_SpacetimeData(u=u_hf, s=s, uname=['u_hf'], sname=sname)
          call Pack_SpacetimeData(u=u_xf, s=s, uname=['u_xf'], sname=sname)
          call Pack_SpacetimeData( &
              u=u_hf-u_xf, s=s, uname=['error'], sname=sname)

          write(filename, '(A,A,I0)') &
              trim(problem_name),'__cf_interpol_to_level_',l+1

          call ExportVTK_SpacetimeData( x     = mlsdc%level(l+1)%cl_operator%x &
                                      , t     = t_ges                          &
                                      , s     = s                              &
                                      , sname = sname                          &
                                      , file  = trim(adjustl(filename))        )
          deallocate(t_ges, s, sname)

        end if

      end associate
    end do

   end if

  ! collocation residual test .................................................

  if (residual_switch > 0) then

    write(*,'(/,A)') 'collocation residual test'

    do l = 1, n_level
     call GetExactSolution(mlsdc%level(l), t_0, t_1, u_x % level(l)%val)
    end do

    do l = 1, n_level
      associate( u      => u_x       % level (l) % val    &
               , r      => u_h       % level (l) % val    &
               , m_time => mlsdc     % level (l) % m_time &
               , n_time => mlsdc_opt % n_time(l)          )

        call mlsdc % level(l) % ApplyOperator(dt_slab, t_0, u, r)

        r_max = maxval(abs(r))
        write(*,'(2X,A,I3,A,ES10.3)') 'level',l,': r_max =',r_max

        if (residual_switch > 1) then ! visualization

          allocate(t_ges(0:m_time, 1:n_time))
          call mlsdc % level(l) % GetTimeMesh(t_0, t_1, t_ges)
          call Pack_SpacetimeData(u=r, s=s, uname=['r'], sname=sname)
          write(filename,'(A,A,I0)') trim(problem_name),'__residual_level_',l

          call ExportVTK_SpacetimeData( x     = mlsdc%level(l)%cl_operator%x &
                                      , t     = t_ges                        &
                                      , s     = s                            &
                                      , sname = sname                        &
                                      , file  = trim(adjustl(filename))      )
          deallocate(t_ges, s, sname)

        end if

      end associate
    end do

  end if

  ! fine-to-coarse restriction test ...........................................

  if (restriction_switch > 0) then

    write(*,'(/,A)') 'fine-to-coarse restriction test'

    do l = n_level, 2, -1
      associate( u_xf      => u_x       % level  (l  ) % val              &
               , p_space_f => mlsdc_opt % p_space(l  )                    &
               , n_space_f => mlsdc_opt % n_space(l  )                    &
               , m_time_f  => mlsdc     % level  (l  ) % m_time           &
               , n_time_f  => mlsdc_opt % n_time (l  )                    &
               , m_time_c  => mlsdc     % level  (l-1) % m_time           &
               , n_time_c  => mlsdc_opt % n_time (l-1)                    &
               , r_hf      => u_h       % level  (l  ) % val              &
               , r_hc      => u_h       % level  (l-1) % val              &
               , Me_f      => mlsdc     % level  (l  ) % cl_operator % Me &
               , wt_f      => mlsdc     % level  (l  ) % cl_sdc      % w  &
               , nc        => mlsdc     % level  (l  ) % cl_problem  % nc )

        ! timestep fine
        dt_f = (t_1 - t_0) / n_time_f

        ! residual like variable
        do i = 1, n_space_f
          do c = 1, nc
            do j = 0, m_time_f
              do k = 1, n_time_f
                r_hf(:,i,c,j,k) = Me_f * wt_f(j) * dt_f * u_xf(:,i,c,j,k)
              end do
            end do
          end do
        end do

        ! restrict
        call mlsdc % level(l-1) % Restrict_FC(r_hf, r_hc)

        ! integral
        int_f = sum(r_hf)
        int_c = sum(r_hc)

        err_max = abs(int_f - int_c)
        write(*,'(2X,2(A,I3),A,ES10.3)') &
            'level', l, ' to', l-1, ': err_max =', err_max

        if (restriction_switch > 1) then ! visualization

          allocate(t_ges(0:m_time_c, 1:n_time_c))
          call mlsdc%level(l-1)%GetTimeMesh(t_0, t_1, t_ges)
          call Pack_SpacetimeData(u=r_hc, s=s, uname=['r_h'], sname=sname)

          write(filename,'(A,A,I0)') &
              trim(problem_name),'__fc_restrict_to_level_',l-1

          call ExportVTK_SpacetimeData( &
              x     = mlsdc % level(l-1) % cl_operator % x &
            , t     = t_ges                                &
            , s     = s                                    &
            , sname = sname                                &
            , file  = trim(adjustl(filename))              )
          deallocate(t_ges, s, sname)

        end if

      end associate
    end do

  end if

  ! test of the predictor .....................................................

  if (predictor_switch > 0) then

    write(*,'(/,A)') 'test of the predictor'

    do l = n_level, 1, -1
      associate( u_x    => u_x       % level (l) % val    &
               , u_h    => u_h       % level (l) % val    &
               , m_time => mlsdc     % level (l) % m_time &
               , n_time => mlsdc_opt % n_time(l)          )

        ! set approximate solution to zero and initial condition
        u_h = 0.
        u_h(:,:,:,0,1) = u_x(:,:,:,0,1)
        ! predictor
        call mlsdc % level(l) % ApplyPredictor(dt_slab, t_0, u_h)

        err_max = maxval(abs(u_h - u_x))
        write(*,'(2X,A,I3,A,ES10.3)') 'error on level ',l,': err_max =',err_max

        if (predictor_switch > 1) then ! visualization

          allocate(t_ges(0:m_time, 1:n_time))
          call mlsdc%level(l)%GetTimeMesh(t_0, t_1, t_ges)
          call Pack_SpacetimeData(u=u_h, s=s, uname=['u_h'], sname=sname)
          call Pack_SpacetimeData(u=u_x, s=s, uname=['u_x'], sname=sname)
          call Pack_SpacetimeData(u=u_h-u_x, s=s, uname=['error'], sname=sname)

          write(filename,'(A,A,I0)') trim(problem_name),'__predictor_level_',l

          call ExportVTK_SpacetimeData( x     = mlsdc%level(l)%cl_operator%x &
                                      , t     = t_ges                        &
                                      , s     = s                            &
                                      , sname = sname                        &
                                      , file  = trim(adjustl(filename))      )
          deallocate(t_ges, s, sname)

        end if

      end associate
    end do

  end if

  ! test of the corrector .....................................................

  if (corrector_switch > 0) then

    write(*,'(/,A)') 'test of the corrector'

    do l = n_level, 1, -1
      associate( u_x     => u_x       % level  (l) % val              &
               , u_h     => u_h       % level  (l) % val              &
               , p_space => mlsdc_opt % p_space(l)                    &
               , n_space => mlsdc_opt % n_space(l)                    &
               , m_time  => mlsdc     % level  (l) % m_time           &
               , n_time  => mlsdc_opt % n_time (l)                    &
               , Me      => mlsdc     % level  (l) % cl_operator % Me &
               , nc      => mlsdc     % level  (l) % cl_problem  % nc )

        ! set approximate solution to zero and initial condition
        u_h = 0.
        u_h(:,:,:,0,1) = u_x(:,:,:,0,1)

        select case(mg_start)
          case(0)
            do i = 0, m_time
              do j = 1, n_time
                u_h(:,:,:,i,j) = u_x(:,:,:,0,1)
              end do
            end do
          case(1)
            ! predictor
            call mlsdc % level(l) % ApplyPredictor(dt_slab, t_0, u_h)
          case(2)
            ! cascade
        end select

        ! set FAS defect correction
        allocate(g(0:p_space, 1:n_space, 1:nc, 0:m_time, 1:n_time))
        if (l == n_level) then
          g = 0.
        else
          allocate(v(0:p_space, 1:n_space, 1:nc, 0:m_time, 1:n_time))
          ! fine solution restriction
          call mlsdc % level(l+1) % Project_FC(u_hf, v)
          ! get residual
          allocate(r_c(0:p_space, 1:n_space, 1:nc, 0:m_time, 1:n_time))
          call mlsdc % level(l) % ApplyOperator(dt_slab, t_0, v, r_c)
          ! restrict fine residual
          allocate(r_fc(0:p_space, 1:n_space, 1:nc, 0:m_time, 1:n_time))
          call mlsdc % level(l) % Restrict_FC(r_f, r_fc)
          ! calculate G
          g = r_c - r_fc
          deallocate(u_hf, r_f, r_c, r_fc, v)
        end if

        ! corrector
        g = 0. ! for tests this can also be commented out
        if (estimate_errors) then
          call TestErrorEstimator( level   = mlsdc % level(l) &
                                 , dt      = dt_slab          &
                                 , t_0     = t_0              &
                                 , g       = g                &
                                 , u_h     = u_h              &
                                 , u_x     = u_x              &
                                 , n_sweep = n_sweep(l)       )
        else
          call mlsdc % level(l) % ApplyCorrector( &
              dt_slab, t_0, g, u_h, n_sweep(l))
        end if
        deallocate(g)

        err_max = maxval(abs( u_h(:,:,:,m_time,n_time) &
                              - u_x(:,:,:,m_time,n_time)))
        err_2 = 0
        do k = 1, n_space
        do i = 0, p_space
          err   = u_h(i,k,nc,m_time,n_time) - u_x(i,k,nc,m_time,n_time)
          err_2 = err_2 + Me(i) * err**2
        end do
        end do

        write(*,'(2X,A,I3,A,ES10.3)') &
            'sdc error on level ', l, ': err_max =', err_max
        write(*,'(2X,A,I3,A,ES10.3)') &
            'sdc error on level ', l, ': err_2 =', sqrt(err_2)

        ! save fine variables to calculate G
        allocate(u_hf(0:p_space, 1:n_space, 1:nc, 0:m_time,1:n_time))
        allocate(r_f(0:p_space, 1:n_space, 1:nc, 0:m_time,1:n_time))
        u_hf = u_h
        ! get residual
        call mlsdc % level(l) % ApplyOperator(dt_slab, t_0, u_hf, r_f)

        if (corrector_switch > 1) then ! visualization

          allocate(t_ges(0:m_time, 1:n_time))
          call mlsdc%level(l)%GetTimeMesh(t_0, t_1, t_ges)
          call Pack_SpacetimeData(u=u_h, s=s, uname=['u_h'], sname=sname)
          call Pack_SpacetimeData(u=u_x, s=s, uname=['u_x'], sname=sname)
          call Pack_SpacetimeData(u=u_h-u_x, s=s, uname=['error'], sname=sname)

          write(filename,'(A,A,I0)') trim(problem_name),'__corrector_level_',l

          call ExportVTK_SpacetimeData( x     = mlsdc%level(l)%cl_operator%x &
                                      , t     = t_ges                        &
                                      , s     = s                            &
                                      , sname = sname                        &
                                      , file  = trim(adjustl(filename))      )
          deallocate(t_ges, s, sname)

        end if

      end associate
    end do

  end if

  ! test of the v-cycle ........................................................

  if (vcycle_switch > 0) then

    ! set to exact solution
    do l = 1, n_level
      call GetExactSolution(mlsdc%level(l), t_0, t_1, u_h % level(l)%val)
      call GetExactSolution(mlsdc%level(l), t_0, t_1, u_x % level(l)%val)
    end do

    write(*,'(/,A)') 'test of the v-cycle'

    call cpu_time(t_run_0)

    ! set solution before entering the V-cycle
    do l = n_level, 1, -1
      associate( u_x => u_x % level(l) % val &
               , u_h => u_h % level(l) % val )

        ! set approximate solution to zero and initial condition
        if (cl_problem % HasExactSolution()) then
          u_h = 0.
          u_h(:,:,:,0,1) = u_x(:,:,:,0,1)
        else
          call cl_problem % GetInitialValues( &
              mlsdc % level(l) % cl_operator, u_h(:,:,:,0,1))
        end if

      end associate
    end do

    select case(mg_start)

      case(0)

        ! constant start
        do l = 1, n_level
        associate( u_h     => u_h       % level(l)   % val    &
                 , u_x     => u_x       % level(l)   % val    &
                 , m_time  => mlsdc     % level  (l) % m_time &
                 , n_time  => mlsdc_opt % n_time (l)          )
          do i = 0, m_time
            do j = 1, n_time
              u_h(:,:,:,i,j) = u_x(:,:,:,0,1)
            end do
          end do
        end associate
        end do

      case(1)

        ! predictor start
        do l = 1, n_level
        associate( u_h => u_h % level(l) % val )
          call mlsdc % level(l) % ApplyPredictor(dt_slab, t_0, u_h)
        end associate
        end do

      case(2)

        ! cascade start
        call CL_MLSDC_Cascade_1d(mlsdc, t_0, dt_slab, 1, u_h)

      case(3)

        ! FMG start
        call CL_MLSDC_FMG_1D( mlsdc, t_0, dt_slab, 1, n_fmg_cycle      &
                            , n_coarse, .true., u_h, u_x, coarse_reset )

    end select

    ! enter v cycle
    call CL_MLSDC_V_Cycle_1D( mlsdc, t_0, dt_slab, 1, 1, n_coarse &
                            , n_cycle, u_h, u_x, .true.             &
                            , coarse_reset=coarse_reset             )

    call cpu_time(t_run)

    do l = n_level, 1, -1
      associate(  u_x     => u_x       % level  (l) % val              &
                , u_h     => u_h       % level  (l) % val              &
                , p_space => mlsdc_opt % p_space(l)                    &
                , n_space => mlsdc_opt % n_space(l)                    &
                , m_time  => mlsdc     % level  (l) % m_time           &
                , n_time  => mlsdc_opt % n_time (l)                    &
                , Me      => mlsdc     % level  (l) % cl_operator % Me &
                , nc      => mlsdc     % level  (l) % cl_problem  % nc )

        err_max = maxval(abs( u_h(:,:,:,m_time,n_time) &
                              - u_x(:,:,:,m_time,n_time)))

        err_2 = 0
        do k = 1, n_space
        do i = 0, p_space
          err   = u_h(i,k,nc,m_time,n_time) - u_x(i,k,nc,m_time,n_time)
          err_2 = err_2 + Me(i) * err**2
        end do
        end do

        write(*,'(2X,A,I3,A,ES10.3)') &
            'sdc error on level ', l, ': err_max =', err_max
        write(*,'(2X,A,I3,A,ES10.3)') &
            'v error on level ', l, ': err_2 =', sqrt(err_2)

      end associate
    end do
    write(*,'(2X,A,ES10.3)') 'v run_time = ', (t_run - t_run_0)

  end if

contains

  !---------------------------------------------------------------------------
  !> Tests the error estimator after each SDC correction sweep
  !>
  !> The temporal estimate is the maximum of the iteration error (change since
  !> the previous sweep) and the modified truncation error.

  subroutine TestErrorEstimator(level, dt, t_0, g, u_h, u_x, n_sweep)
    class(CL_MLSDC_Level_1D), intent(in) :: level !< space-time level
    real(RNP),             intent(in)    :: dt  !< size of the time slice
    real(RNP),             intent(in)    :: t_0 !< start time of the slice
    real(RNP), contiguous, intent(in)    :: g(0:,:,:,0:,:)   !< FAS correction
    real(RNP), contiguous, intent(inout) :: u_h(0:,:,:,0:,:) !< approximation
    real(RNP), contiguous, intent(in)    :: u_x(0:,:,:,0:,:) !< exact solution
    integer,               intent(in)    :: n_sweep !< number of sweeps

    type(ErrorEstimator)              :: estimator
    type(StandardElementOperators_1D) :: seop

    real(RNP), allocatable :: VL_inv_x(:,:), VL_inv_t(:,:)
    real(RNP), allocatable :: u_old(:)
    real(RNP) :: err_2, err_x, err_iter, err_trunc
    integer   :: i, e, k

    associate( p_space => level % p_space          &
             , p_time  => level % p_time           &
             , m_time  => level % m_time           &
             , n_time  => level % n_time           &
             , nc      => level % cl_problem % nc  &
             , cl_sdc  => level % cl_sdc            &
             , Me      => level % cl_operator % Me &
             , dx      => level % cl_operator % dx )

      ! initialization .........................................................

      e = estimator_element

      allocate(VL_inv_x(0:p_space,0:p_space))
      allocate(VL_inv_t(0:p_time ,0:p_time ))
      allocate(u_old(0:p_space))

      u_old = u_h(:,e,nc,m_time,n_time)

      seop = StandardElementOperators_1D(p_space, 'L')
      call seop % Get_Inverse_Legendre_VDM(VL_inv_x)
      seop = StandardElementOperators_1D(p_time, cl_sdc % nodes)
      call seop % Get_Inverse_Legendre_VDM(VL_inv_t)

      write(*,'(A,I0,A,I0,A,A,A,ES24.16,A,L1)') &
          'ESTIMATOR_CONFIG N_fit=', n_fit, ' element=', e, &
          ' nodes=', trim(cl_sdc % nodes), ' dt=', dt, &
          ' fit_amplitudes=', fit_amplitudes

      ! SDC sweeps .............................................................

      do k = 1, n_sweep

        call level % ApplyCorrector(dt, t_0, g, u_h, 1)

        ! exact error
        err_2 = sum(Me * ( u_h(:,e,nc,m_time,n_time) &
                        - u_x(:,e,nc,m_time,n_time) )**2)
        err_2 = sqrt(err_2)

        ! spatial estimate, using four fitted modes
        call estimator % Error_Est_1D( u        = u_h(:,e,nc,m_time,n_time) &
                                     , N        = 4                         &
                                     , decay    = 1                         &
                                     , quad     = .true.                    &
                                     , temporal = .false.                   &
                                     , nodes    = 'L'                       &
                                     , VL_inv   = VL_inv_x                  &
                                     , fit_amplitudes = fit_amplitudes      )
        err_x = sqrt(dx / 2) * estimator % err_est

        ! iteration and modified truncation errors
        err_iter = sqrt(sum(Me * (u_h(:,e,nc,m_time,n_time) - u_old)**2))
        err_trunc = 0
        do i = 0, p_space
          if (cl_sdc % nodes == 'RR') then
            ! Radau-right excludes the initial value from the modal fit.
            call estimator % Error_Est_1D &
                ( u        = u_h(i,e,nc,1:m_time,n_time) &
                , N        = n_fit                       &
                , decay    = 1                           &
                , quad     = .false.                     &
                , temporal = .true.                      &
                , nodes    = 'RR'                        &
                , VL_inv   = VL_inv_t                    &
                , fit_amplitudes = fit_amplitudes        )
          else
            call estimator % Error_Est_1D &
                ( u        = u_h(i,e,nc,0:p_time,n_time) &
                , N        = n_fit                       &
                , decay    = 1                           &
                , quad     = .false.                     &
                , temporal = .true.                      &
                , nodes    = cl_sdc % nodes              &
                , VL_inv   = VL_inv_t                    &
                , fit_amplitudes = fit_amplitudes        )
          end if
          err_trunc = err_trunc + Me(i) * estimator % err_est**2
        end do
        err_trunc = sqrt(err_trunc)

        write(*,'(A,I0,4(A,ES24.16))') 'ESTIMATOR_RESULT sweep=', k, &
            ' exact=', err_2, ' spatial=', err_x, &
            ' iteration=', err_iter, ' truncation=', err_trunc

        u_old = u_h(:,e,nc,m_time,n_time)

      end do

    end associate

  end subroutine TestErrorEstimator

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

end program Test_Components_MLSDC
