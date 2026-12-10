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

!> summary:  MLSDC FMG for 1D conservation laws
!> author:   Erik Pfister-Hoffmann
!> date:     2023/12/09
!===============================================================================

module CL__MLSDC__FMG__1D
  use Kind_Parameters
  use Constants
  use CL__MLSDC__1D
  use CL__MLSDC__Variable__1D
  use CL__MLSDC__V_Cycle__1D
  implicit none
  private

  public :: CL_MLSDC_FMG_1D

contains

  !-----------------------------------------------------------------------------
  !> Execution of the MLSDC FMG start
  !> Variable names:
  !> I before a variable name indicates an interpolated variable
  !> Index f indicates the finer grid of the iteration
  !> Index c indicates the coarser grid of the iteration

  subroutine CL_MLSDC_FMG_1D( mlsdc, t, dt, n_s, n_C, n_coarse  &
                            , post_smooth, u, u_x, coarse_reset )
    class(CL_MLSDC_1D),          intent(in)    :: mlsdc
    real(RNP), intent(in) :: t        !< start time
    real(RNP), intent(in) :: dt       !< thickness of time slab
    integer,   intent(in) :: n_s      !< number of smoothing sweeps
    integer,   intent(in) :: n_C      !< cycles per added level
    integer,   intent(in) :: n_coarse !< coarse sweeps
    logical,   intent(in) :: post_smooth
    class(CL_MLSDC_Variable_1D), intent(inout) :: u   !< approximate solution
    class(CL_MLSDC_Variable_1D), intent(inout) :: u_x !< exact solution
    logical, optional,           intent(in)    :: coarse_reset
      !< use projected fine solution as coarse initial iterate [.true.]

    ! internal variables .......................................................
    integer :: l, l_top
    type(CL_MLSDC_Variable_1D), allocatable, save :: g ! FAS RHS

    logical :: reset_coarse

    ! initialization ...........................................................

    reset_coarse = .true.
    if (present(coarse_reset)) reset_coarse = coarse_reset

    ! identify top level
    do l_top = 1, size(mlsdc % level)
      if (mlsdc % level(l_top) % is_top) exit
    end do

    g = CL_MLSDC_Variable_1D(mlsdc)

    ! coarse to fine ...........................................................

    do l = 1, l_top - 1
      associate( Iu_c => u % level(l+1) % val &
               , u_c  => u % level(l  ) % val &
               , g_c  => g % level(l  ) % val )

        if (l == 1) then
          call mlsdc % level(1) % ApplyPredictor(dt, t, u_c)
          g_c = 0.0
          call mlsdc % level(1) % ApplyCorrector(dt, t, g_c, u_c, n_s)
        else
          call CL_MLSDC_V_Cycle_1D( mlsdc, t, dt, 1, 1, n_coarse, n_C &
                                  , u, u_x, post_smooth, fmgl=l        &
                                  , coarse_reset=reset_coarse          )
        end if
        ! interpolate to finer grid
        call mlsdc % level(l) % Interpolate_CF(u_c, Iu_c, complete=(l == 1))

        ! reconstruct omitted initial nodes
        call mlsdc % level(l) % InterpolateInitial_CF(u_c, Iu_c)

      end associate
    end do

    ! finalization .............................................................

    deallocate(g)

  end subroutine CL_MLSDC_FMG_1D

end module CL__MLSDC__FMG__1D
