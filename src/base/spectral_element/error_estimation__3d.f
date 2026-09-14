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

  use Error_Estimator

  implicit none
  private

  type, public :: ErrorEstimator_3D
    real(RNP)  :: err_est_s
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
    err_trunc = Calculate_truncation_error(u(:,:,:,mt), N, decay, nodes, &
                                           VL_inv_x, VL_inv_y, VL_inv_z, &
                                           Mx, My, Mz)
    
    ! Get 3D spatial quadrature error
    err_quad = Calculate_quadrature_error(u_le)

    ! Calculate total spatial error estimate
    this % err_est_s = err_trunc + err_quad

    ! Calculate temporal (truncation) error estimate
    this % err_est_t = Calculate_temporal_error(u, v, N, decay, nodes, VL_inv_t, &
                                                Mx, My, Mz)

  end subroutine Error_Est_3D
    
  function Compute_u_le_3D(u, px, py, pz, VL_inv_x, VL_inv_y, &
                           VL_inv_z) result(u_le)
    real(RNP), intent(in)  :: u(:,:,:)
    real(RNP), intent(in) :: VL_inv_x(:,:), VL_inv_y(:,:), VL_inv_z(:,:)
    integer,   intent(in)  :: px, py, pz
    real(RNP) :: u_le(0:px,0:py,0:pz)
    real(RNP) :: line_x(0:px), line_y(0:py), line_z(0:pz)
    integer   :: i, j, k

    u_le = ZERO

    ! Calculate only the three modal lines required for the quadrature error.
    ! Contracting the two transverse directions first avoids forming the full
    ! 3D coefficient tensor.
    do i = 0, px
      line_x(i) = dot_product(VL_inv_y(py,:), &
                    matmul(u(i,:,:), VL_inv_z(pz,:)))
    end do
    u_le(:,py,pz) = matmul(VL_inv_x, line_x)

    do j = 0, py
      line_y(j) = dot_product(VL_inv_x(px,:), &
                    matmul(u(:,j,:), VL_inv_z(pz,:)))
    end do
    u_le(px,:,pz) = matmul(VL_inv_y, line_y)

    do k = 0, pz
      line_z(k) = dot_product(VL_inv_x(px,:), &
                    matmul(u(:,:,k), VL_inv_y(py,:)))
    end do
    u_le(px,py,:) = matmul(VL_inv_z, line_z)

  end function Compute_u_le_3D

  function Calculate_truncation_error(u, N, decay, nodes, VL_inv_x, &
           VL_inv_y, VL_inv_z, Mx, My, Mz) result(err_trunc)

    real(RNP),    intent(in) :: u(0:,0:,0:)
    integer,      intent(in) :: N, decay
    character(2), intent(in) :: nodes
    real(RNP),    intent(in) :: VL_inv_x(0:,0:), VL_inv_y(0:,0:),VL_inv_z(0:,0:)
    real(RNP),    intent(in) :: Mx(0:), My(0:), Mz(0:)
    real(RNP)                :: err_trunc
    type(ErrorEstimator)     :: est_1d
    integer                  :: px, py, pz
    integer                  :: i, j, k

    px = ubound(u, 1)
    py = ubound(u, 2)
    pz = ubound(u, 3)

    err_trunc = ZERO

    ! x-direction
    do j = 0, py
      do k = 0, pz
        call est_1d % Error_Est_1D(u(:,j,k),N,decay,.false.,.false.,nodes,VL_inv_x)
        err_trunc = err_trunc + My(j)*Mz(k) * est_1d % err_est **2
      end do
    end do

    ! y-direction
    do i = 0, px
      do k = 0, pz
        call est_1d % Error_Est_1D(u(i,:,k),N,decay,.false.,.false.,nodes,VL_inv_y)
        err_trunc = err_trunc + Mx(i)*Mz(k) * est_1d % err_est **2
      end do
    end do

    ! z-direction
    do i = 0, px
      do j = 0, py
        call est_1d % Error_Est_1D(u(i,j,:),N,decay,.false.,.false.,nodes,VL_inv_z)
        err_trunc = err_trunc + Mx(i)*My(j) * est_1d % err_est **2
      end do
    end do

    err_trunc = sqrt(err_trunc)

  end function Calculate_truncation_error

  function Calculate_quadrature_error(u_le) result(err_quad)
    real(RNP), intent(in) :: u_le(0:,0:,0:)
    real(RNP)             :: err_quad
    integer               :: px, py, pz
    integer               :: i

    px = ubound(u_le, 1)
    py = ubound(u_le, 2)
    pz = ubound(u_le, 3)

    err_quad = ZERO

    ! x-direction
    do i = 0, px
      err_quad = err_quad + 8*u_le(i,py,pz)**2 / ((2*i+1)*(2*py+1)*(2*pz+1))
    end do

    ! y-direction
    do i = 0, py
      err_quad = err_quad + 8*u_le(px,i,pz)**2 / ((2*px+1)*(2*i+1)*(2*pz+1))
    end do

    ! z-direction
    do i = 0, pz
      err_quad = err_quad + 8*u_le(px,py,i)**2 / ((2*px+1)*(2*py+1)*(2*i+1))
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
    type(ErrorEstimator)     :: est_1d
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
          call est_1d % Error_Est_1D(u(i,j,k,:),N,decay,.false.,.true.,nodes,VL_inv_t)    
          err_trunc = err_trunc + Mx(i)*My(j)*Mz(k) * est_1d%err_est**2

          ! Embedded error
          err_emb = err_emb + Mx(i)*My(j)*Mz(k) * (u(i,j,k,mt) - v(i,j,k,mt))**2
        end do
      end do
    end do

    write(*,*) "trunc, emb = ", err_trunc, err_emb

    err_t = max(err_trunc, err_emb)
    err_t = sqrt(err_t)

  end function Calculate_temporal_error
  
end module Error_Estimator__3D
