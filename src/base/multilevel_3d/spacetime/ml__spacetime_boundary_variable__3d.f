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

!> summary:  3D multilevel spacetime boundary variable
!> author:   Erik Pfister
!> date:     2026/05/19
!===============================================================================

module ML__Spacetime_Boundary_Variable__3D
  use Boundary_Variable__3D
  use ML__Spacetime_Operators__3D
  implicit none
  private

  public :: ML_SpacetimeBoundaryVariable_3D
  public :: SpacetimeBoundaryVariableArray_3D

  !-----------------------------------------------------------------------------
  !> Array comprising variables on all boundaries and SDC nodes on one mesh level

  type SpacetimeBoundaryVariableArray_3D
    type(BoundaryVariable_3D), allocatable :: var(:,:) !< variables per boundary and SDC node
  end type SpacetimeBoundaryVariableArray_3D

  !-----------------------------------------------------------------------------
  !> 3D multilevel spacetime boundary variable
  !>
  !> The values are accessed via
  !>
  !>     bv % level(l) % var(b,m) % val
  !>
  !> where
  !>
  !>   - `1 ≤ l ≤ l_top`: level
  !>   - `1 ≤ b ≤ n_bound(l)`: boundary ID
  !>   - `0 ≤ m ≤ n_sub(l)`: SDC node ID

  type ML_SpacetimeBoundaryVariable_3D
    type(SpacetimeBoundaryVariableArray_3D), allocatable :: level(:)
      !< boundary variables per level
  contains
    procedure :: Init => Init_ML_SpacetimeBoundaryVariable_3D
  end type ML_SpacetimeBoundaryVariable_3D

contains

  !-----------------------------------------------------------------------------
  !> Initialize multilevel spacetime boundary variable with nc components
  !>
  !> The optional argument `l_top` can be passed to restrict the top level to a
  !> value lower than `size(ml_op%sem)`.

  subroutine Init_ML_SpacetimeBoundaryVariable_3D(this, ml_op, nc, l_top)
    class(ML_SpacetimeBoundaryVariable_3D), intent(inout) :: this
    class(ML_SpacetimeOperators_3D),        intent(in)    :: ml_op
    integer,                                intent(in)    :: nc
    integer,                      optional, intent(in)    :: l_top

    integer :: b, l, m, l_top_

    if (allocated(this%level)) deallocate(this%level)

    if (present(l_top)) then
      l_top_ = min(size(ml_op%sem), l_top)
    else
      l_top_ = size(ml_op%sem)
    end if

    allocate(this%level(l_top_))

    do l = 1, size(this%level)

      allocate(this % level(l) % var( ml_op % sem(l) % mesh % n_bound &
                                    , 0:ml_op % sdc(l) % n_sub        ))

      do m = 0, ml_op % sdc(l) % n_sub
      do b = 1, ml_op % sem(l) % mesh % n_bound
        call this % level(l) % var(b,m) %                   &
                 Init( ml_op % sem(l) % mesh % boundary(b)  &
                     , ml_op % sem(l) % std_op % po         &
                     , nc                                   )
      end do
      end do

    end do

  end subroutine Init_ML_SpacetimeBoundaryVariable_3D

  !=============================================================================

end module ML__Spacetime_Boundary_Variable__3D
