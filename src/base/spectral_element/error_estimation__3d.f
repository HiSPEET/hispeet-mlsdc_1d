!> summary: 3D Error Estimator
!> author:  Matti Schulze, Erik Pfister
!> date:    2026/04/28
!> license: Institute of Fluid Dynamics, TU Dresden, 01062 Dresden, Germany
!>
!> Error Estimator for 3D elements
!> Evaluates L2 error
!>
!> TODO: documentation
!=============================================================================

module Error_Estimator__3D
  use Kind_Parameters, only: RNP
  use Constants,       only: ZERO

  use Error_Estimator, only: Error_1D

  implicit none
  private

  type, public :: ErrorEstimator_3D
    real(RNP)  :: err_est_s
    real(RNP)  :: err_est_s_trunc
    real(RNP)  :: err_est_s_quad
    real(RNP)  :: err_est_t

  contains 
    procedure  :: Error_Est_3D
  end type ErrorEstimator_3D

contains

  !----------------------------------------------------------------------------
  !> Error estimator 3D

  subroutine Error_Est_3D(this, u, v, N, decay, nodes, VL_inv_x, VL_inv_y, &
                          VL_inv_z, VL_inv_t, Mx, My, Mz)
    class(ErrorEstimator_3D), intent(inout) :: this
    real(RNP),    intent(in) :: u(0:,0:,0:,0:)
    real(RNP),    intent(in) :: v(0:,0:,0:,0:) ! u from sweep k-1
    integer,      intent(in) :: N, decay
    character(2), intent(in) :: nodes
    real(RNP),    intent(in) :: VL_inv_x(0:,0:), VL_inv_y(0:,0:),VL_inv_z(0:,0:)
    real(RNP),    intent(in) :: VL_inv_t(0:,0:)
    real(RNP),    intent(in) :: Mx(0:), My(0:), Mz(0:) ! quadrature weights
    real(RNP), allocatable   :: u_le(:,:,:)
    real(RNP)                :: err_trunc, err_quad 
    integer                  :: px, py, pz, mt

    px = ubound(u, 1)
    py = ubound(u, 2)
    pz = ubound(u, 3)
    mt = ubound(u, 4)

    ! Get 3D Legendre coefficients for spatial quad error
    u_le = Compute_u_le_3D(u(:,:,:,mt), px, py, pz, VL_inv_x, VL_inv_y, &
                           VL_inv_z)

    ! Get 3D spatial truncation error
    err_trunc = Calculate_truncation_error(u_le, N, decay, nodes)
    
    ! Get 3D spatial quadrature error
    err_quad = Calculate_quadrature_error(u_le)

    ! Retain both contributions for diagnostics and adaptation studies.
    this % err_est_s_trunc = err_trunc
    this % err_est_s_quad  = err_quad

    ! Calculate total spatial error estimate
    this % err_est_s = sqrt(err_trunc**2 + err_quad**2)

    ! Calculate temporal (truncation) error estimate
    this % err_est_t = Calculate_temporal_error(u, v, N, decay, nodes, VL_inv_t, &
                                                Mx, My, Mz)

  end subroutine Error_Est_3D
    
  function Compute_u_le_3D(u, px, py, pz, VL_inv_x, VL_inv_y, &
                           VL_inv_z) result(u_le)
    real(RNP), intent(in) :: u(0:,0:,0:)
    real(RNP), intent(in) :: VL_inv_x(0:,0:), VL_inv_y(0:,0:), VL_inv_z(0:,0:)
    integer, intent(in) :: px, py, pz
    real(RNP) :: u_le(0:px,0:py,0:pz)
    integer :: i, j, k

    ! Transform every direction to obtain the full tensor of modal coefficients.
    do k = 0, pz
      do j = 0, py
        u_le(:,j,k) = matmul(VL_inv_x, u(:,j,k))
      end do
    end do
    do k = 0, pz
      do i = 0, px
        u_le(i,:,k) = matmul(VL_inv_y, u_le(i,:,k))
      end do
    end do
    do j = 0, py
      do i = 0, px
        u_le(i,j,:) = matmul(VL_inv_z, u_le(i,j,:))
      end do
    end do

  end function Compute_u_le_3D

  ! Keep special handling local to the 3D caller. The shared 1D fit is unchanged.
  function Estimate_modal_line(coeff, p, decay, N, quad, temporal, nodes) result(err)
    real(RNP), intent(in) :: coeff(:)
    integer, intent(in) :: p, decay, N
    logical, intent(in) :: quad, temporal
    character(*), intent(in) :: nodes
    real(RNP) :: err

    err = ZERO
    ! The shared filter reads two entries; constant/zero modal lines have no tail.
    if (p == 0 .or. all(coeff(2:) == ZERO)) then
      if (quad) err = sqrt(2.0_RNP / real(2*p+1,RNP)) * abs(coeff(p+1))
      return
    end if
    err = Error_1D(coeff, p, decay, N, quad, temporal, nodes)
  end function Estimate_modal_line

  function Calculate_truncation_error(u_le, N, decay, nodes) result(err_trunc)
    real(RNP), intent(in) :: u_le(0:,0:,0:)
    integer, intent(in) :: N, decay
    character(2), intent(in) :: nodes
    real(RNP) :: err_trunc, line_error
    integer :: px, py, pz, i, j, k

    px = ubound(u_le, 1)
    py = ubound(u_le, 2)
    pz = ubound(u_le, 3)
    err_trunc = ZERO

    ! Mavriplis line-by-line extrapolation with transverse Legendre norms.
    ! Contributions unresolved in multiple directions are neglected.
    do j = 0, py
      do k = 0, pz
        line_error = Estimate_modal_line(u_le(:,j,k), px, decay, N, .false., .false., nodes)
        err_trunc = err_trunc + 4*line_error**2 / (real(2*j+1,RNP)*real(2*k+1,RNP))
      end do
    end do
    do i = 0, px
      do k = 0, pz
        line_error = Estimate_modal_line(u_le(i,:,k), py, decay, N, .false., .false., nodes)
        err_trunc = err_trunc + 4*line_error**2 / (real(2*i+1,RNP)*real(2*k+1,RNP))
      end do
    end do
    do i = 0, px
      do j = 0, py
        line_error = Estimate_modal_line(u_le(i,j,:), pz, decay, N, .false., .false., nodes)
        err_trunc = err_trunc + 4*line_error**2 / (real(2*i+1,RNP)*real(2*j+1,RNP))
      end do
    end do
    err_trunc = sqrt(err_trunc)

  end function Calculate_truncation_error

  function Calculate_quadrature_error(u_le) result(err_quad)
    real(RNP), intent(in) :: u_le(0:,0:,0:)
    real(RNP)             :: err_quad
    integer               :: px, py, pz
    integer :: i, j, k

    px = ubound(u_le, 1)
    py = ubound(u_le, 2)
    pz = ubound(u_le, 3)
    err_quad = ZERO

    ! Union of the highest-degree modal faces; count intersections only once.
    do k = 0, pz
      do j = 0, py
        do i = 0, px
          if (i /= px .and. j /= py .and. k /= pz) cycle
          err_quad = err_quad + 8*u_le(i,j,k)**2 / &
            (real(2*i+1,RNP)*real(2*j+1,RNP)*real(2*k+1,RNP))
        end do
      end do
    end do
    err_quad = sqrt(err_quad)

  end function Calculate_quadrature_error

  function Calculate_temporal_error(u, v, N, decay, nodes, VL_inv_t, Mx, My, Mz) &
                                    result(err_t)
    real(RNP),    intent(in) :: u(0:,0:,0:,0:)
    real(RNP),    intent(in) :: v(0:,0:,0:,0:) ! u from sweep k-1
    integer,      intent(in) :: N, decay
    character(2), intent(in) :: nodes
    real(RNP),    intent(in) :: VL_inv_t(0:,0:)
    real(RNP),    intent(in) :: Mx(0:), My(0:), Mz(0:)
    real(RNP)                :: err_trunc, err_emb, err_t
    integer                  :: px, py, pz, mt
    integer                  :: i, j, k

    px = ubound(u, 1)
    py = ubound(u, 2)
    pz = ubound(u, 3)
    mt = ubound(u, 4)

    err_trunc = ZERO
    err_emb   = ZERO
    err_t     = ZERO

    do i = 0, px
      do j = 0, py
        do k = 0, pz
          ! Mavriplis truncation
          err_trunc = err_trunc + Mx(i)*My(j)*Mz(k) * &
            Estimate_modal_line(matmul(VL_inv_t,u(i,j,k,:)), &
                                mt, decay, N, .false., .true., nodes)**2

          ! Embedded error
          err_emb = err_emb + Mx(i)*My(j)*Mz(k) * (u(i,j,k,mt) - v(i,j,k,mt))**2
        end do
      end do
    end do

    err_t = max(err_trunc, err_emb)
    err_t = sqrt(err_t)

  end function Calculate_temporal_error
  
end module Error_Estimator__3D
