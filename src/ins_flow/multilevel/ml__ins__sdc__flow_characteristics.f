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

!> summary:  Evaluation of multilevel SDC flow characteristics
!> author:   Erik Pfister
!> date:     2026/06/17
!===============================================================================

module ML__INS__SDC__Flow_Characteristics__3D
  use Kind_Parameters
  use INS__Flow_Characteristics__3D
  use ML__Spacetime_Variable__3D
  use ML__INS__SDC__3D
  
  implicit none
  private

  public :: ML_INS_SDC_FlowCharacteristics_3D

  !-----------------------------------------------------------------------------
  !> Multilevel incompressible flow statistics

  type ML_INS_SDC_FlowCharacteristics_3D
    type(INS_FlowCharacteristics_3D), allocatable :: flow_char(:)
    integer, private :: proc = -1
    logical, private :: has_errors = .false.
  contains
    procedure :: Evaluate
    procedure :: PrintHeader
    procedure :: PrintValues
  end type ML_INS_SDC_FlowCharacteristics_3D

contains

  !-----------------------------------------------------------------------------
  !> Evaluation of multilevel incompressible flow characteristics

  subroutine Evaluate(this, ml_sdc, t, u, dt, volume, leaf, l_eval)
    class(ML_INS_SDC_FlowCharacteristics_3D), intent(inout) :: this
    class(ML_INS_SDC_Method_3D),    intent(in) :: ml_sdc
    real(RNP),                      intent(in) :: t
    class(ML_SpacetimeVariable_3D), intent(in) :: u
    real(RNP), optional,            intent(in) :: dt
    real(RNP), optional,            intent(in) :: volume
    logical,   optional,            intent(in) :: leaf !< constrain to leaves [F]
    integer,   optional,            intent(in) :: l_eval

    integer :: l, l_top, n

    ! initialization ...........................................................

    if(present(l_eval)) then
      l_top = l_eval
    else
      l_top = size(ml_sdc % ins_op)
    end if


    if (allocated(this % flow_char)) then
      if (size(this % flow_char) /= l_top) then
        deallocate(this % flow_char)
      end if
    end if

    if (.not. allocated(this % flow_char)) then
      allocate(this % flow_char(l_top))
    end if

    this % proc       = ml_sdc % ins_op(1) % mesh % proc
    this % has_errors = ml_sdc % problem % HasExactSolution()

    ! evaluation ...............................................................

    do l = 1, l_top
      n = ml_sdc % ml_op_u % sdc(l) % n_sub
      call this % flow_char(l) % Evaluate( ins_op = ml_sdc % ins_op(l)  &
                               , t      = t                             &
                               , u      = u % level(l) % var(n,1) % val &
                               , dt     = dt                            &
                               , volume = volume                        &
                               , leaf   = leaf                          )
    end do

  end subroutine Evaluate

  !-----------------------------------------------------------------------------
  !> Print header for multilevel incompressible flow characteristics

  subroutine PrintHeader(this, tag)
    class(ML_INS_SDC_FlowCharacteristics_3D), intent(in) :: this
    character(len=*), optional, intent(in) :: tag !< tag placed at end of line

    if (this % proc == 0) then

      !$omp master
      write(*,'(A,2X)'   ,advance='NO') '#'
      write(*,'(2X,A,7X)',advance='NO') 't'
      if (this % flow_char(1) % dt >= 0) then
        write(*,'(2X,A,6X)',advance='NO') 'dt'
      end if
      write(*,'(1X,A,4X)',advance='NO') 'dx_min'
      write(*,'(1X,A,4X)',advance='NO') 'dx_max'
      write(*,'(1X,A,5X)',advance='NO') 'v_max'
      write(*,'(1X,A,5X)',advance='NO') 'e_kin'
      write(*,'(1X,A,5X)',advance='NO') 'div_v'

      if (this % has_errors) then
        write(*,'(1X,A,5X)',advance='NO') 'err_v'
        write(*,'(1X,A,5X)',advance='NO') 'err_p'
      end if

      if (present(tag)) then
        write(*,'(A)') tag
      else
        write(*,*)
      end if
      !$omp end master

    end if

  end subroutine PrintHeader

  !-----------------------------------------------------------------------------
  !> Print incompressible flow characteristics

  subroutine PrintValues(this, tag)
    class(ML_INS_SDC_FlowCharacteristics_3D), intent(in) :: this
    character(len=*), optional, intent(in) :: tag !< tag placed at end of line

    if (this % proc == 0) then
      associate(flow_char => this % flow_char)

        !$omp master
        write(*,'(ES10.3,1X)',advance='NO') flow_char(1) % t
        if (flow_char(1) % dt >= 0) then
          write(*,'(ES10.3,1X)',advance='NO') flow_char(1) % dt
        end if
        write(*,'(ES10.3,1X)',advance='NO') minval(flow_char % dx_min)
        write(*,'(ES10.3,1X)',advance='NO') maxval(flow_char % dx_max)
        write(*,'(ES10.3,1X)',advance='NO') maxval(flow_char % v_max)
        write(*,'(ES10.3,1X)',advance='NO') sum(flow_char % e_kin)
        write(*,'(ES10.3,1X)',advance='NO') sqrt(sum(flow_char % div_v ** 2))

        if (this % has_errors) then
          write(*,'(ES10.3,1X)',advance='NO') sqrt(sum(flow_char % err_v ** 2))
          write(*,'(ES10.3,1X)',advance='NO') sqrt(sum(flow_char % err_p ** 2))
        end if

        if (present(tag)) then
          write(*,'(X,A)') tag
        else
          write(*,*)
        end if
       !$omp end master

      end associate
    end if

  end subroutine PrintValues

  !=============================================================================

end module ML__INS__SDC__Flow_Characteristics__3D
