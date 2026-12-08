!> Routines to compute ESP charges given the potential at the cavity
!  points
module ddx_esp

use ddx_parameters, only: ddx_params_type
use ddx_constants, only: ddx_constants_type
use ddx_workspace, only: ddx_workspace_type
use ddx_multipolar_solutes, only: multipole_electrostatics_0, &
    & build_adj_phi
use ddx_errors, only: ddx_error_type, update_error
use ddx_harmonics, only: ylmscale, fmm_m2p, fmm_m2p_adj_work
use ddx_definitions

implicit none

type ddx_esp_prec_type
    real(dp), allocatable :: inverse_block_diagonal(:,:,:)
end type ddx_esp_prec_type

! TODO: this is a temporary hack to not expose to many things to
! python. Once the code is ported 100% to fortran it can be removed
type(ddx_esp_prec_type) :: prec

contains

!subroutine allocate_esp(params, constants, workspace, prec, mmax, &
!        & eps, ddx_error)
!    implicit none
!    type(ddx_params_type), intent(in) :: params
!    type(ddx_constants_type), intent(in) :: constants
!    type(ddx_workspace_type), intent(inout) :: workspace
!    integer, intent(in) :: mmax
!    type(ddx_esp_prec_type), intent(out) :: prec
!    real(dp), intent(in) :: eps
!    type(ddx_error_type), intent(inout) :: ddx_error
!
!    integer :: info
!
!    allocate(prec % inverse_block_diagonal((mmax+1)**2, &
!        & (mmax+1)**2, params % nsph), stat=info)
!    if (info .ne. 0) then
!        call update_error(ddx_error, &
!            & "Allocation failed in allocate_esp")
!        return
!    end if
!
!    call esp_prec_build(params, constants, workspace, prec, mmax, eps, ddx_error)
!
!end subroutine allocate_esp
!
!subroutine deallocate_esp(prec, ddx_error)
!    implicit none
!    type(ddx_esp_prec_type), intent(inout) :: prec
!    type(ddx_error_type), intent(inout) :: ddx_error
!
!    integer :: info
!
!    deallocate(prec, stat=info)
!    if (info .ne. 0) then
!        call update_error(ddx_error, &
!            & "Deallocation failed in allocate_esp")
!        return
!    end if
!
!end subroutine deallocate_esp

subroutine esp_prec_build(params, constants, workspace, mmax, &
        & eps, ddx_error)
    implicit none
    type(ddx_params_type), intent(in) :: params
    type(ddx_constants_type), intent(in) :: constants
    type(ddx_workspace_type), intent(inout) :: workspace
    integer, intent(in) :: mmax
    !type(ddx_esp_prec_type), intent(inout) :: prec
    real(dp), intent(in) :: eps
    type(ddx_error_type), intent(inout) :: ddx_error

    integer :: info, isph, icav, nbasis, lm
    integer, allocatable :: ipiv(:)
    real(dp),  allocatable :: work(:), vscales(:), vscales_rel(:), &
        & v4pi2lp1(:), probe_multipole(:), fmm_work(:)
    external :: dgetrf, dgetri
    real(dp) :: c(3), tmp_phi

    nbasis = (mmax+1)**2

    if (.not.allocated(prec%inverse_block_diagonal)) then
        allocate(prec % inverse_block_diagonal(nbasis, nbasis, &
            & params % nsph), stat=info)
        if (info .ne. 0) then
            call update_error(ddx_error, &
                & 'Allocation failed in esp_prec_build!')
            return
        end if
        prec % inverse_block_diagonal(:, :, :) = zero
    end if

    allocate(vscales(nbasis**2), vscales_rel(nbasis**2), &
        & v4pi2lp1(mmax + 1), probe_multipole(nbasis), &
        & fmm_work((mmax+1)**2+3*mmax), stat=info)
    if (info .ne. 0) then
        call update_error(ddx_error, &
            & 'Allocation failed in esp_prec_build!')
        return
    end if
    call ylmscale(mmax, vscales, v4pi2lp1, vscales_rel)

    probe_multipole(:) = one

    do isph = 1, params % nsph
        do icav = 1, constants % ncav
            c(:) = constants % ccav(:, icav) - params % csph(:, isph)
            do lm = 1, nbasis
                tmp_phi = zero
                probe_multipole(:) = zero
                probe_multipole(lm) = one
                call fmm_m2p(c, one, mmax, vscales_rel, one, &
                    & probe_multipole, one, tmp_phi)
                tmp_phi = tmp_phi*constants % ui_cav(icav)
                call fmm_m2p_adj_work(c, tmp_phi, one, mmax, &
                    & vscales_rel, one, &
                    & prec % inverse_block_diagonal(:, lm, isph), &
                    & fmm_work)
            end do
        end do
        do lm = 1, nbasis
            prec % inverse_block_diagonal(lm, lm, isph) = &
                & prec % inverse_block_diagonal(lm, lm, isph) + eps**2
        end do
    end do

    ! Allocation of temporaries for the lapack
    allocate(ipiv(nbasis), work(nbasis**2), stat=info)
    if (info .ne. 0) then
        call update_error(ddx_error, &
            & "esp_prec_build: `ipiv` and `work` allocation failed")
        return
    endif

    ! invert the blocks of the preconditioner
    do isph = 1, params % nsph
        call dgetrf(nbasis, nbasis, &
            & prec % inverse_block_diagonal(:, :, isph), nbasis, ipiv, &
            & info)
        if (info .ne. 0) then
            call update_error(ddx_error, &
                & "esp_prec_build: dgetrf failed")
            return
        end if
        call dgetri(nbasis, prec % inverse_block_diagonal(:, :, isph), &
            & nbasis, ipiv, work, nbasis**2, info)
        if (info .ne. 0) then
            call update_error(ddx_error, &
                & "esp_prec_build: dgetri failed")
            return
        end if
    end do

    deallocate(work, ipiv, vscales, vscales_rel, v4pi2lp1, &
        & probe_multipole, fmm_work, stat=info)
    if (info .ne. 0) then
        call update_error(ddx_error, &
            & "deallocation failed in esp_prec_build")
        return
    end if

end subroutine esp_prec_build

subroutine esp_fit(params, constants, workspace, multipoles, mmax, phi_cav)
    implicit none
    type(ddx_params_type), intent(in) :: params
    type(ddx_constants_type), intent(in) :: constants
    type(ddx_workspace_type), intent(inout) :: workspace
    integer, intent(in) :: mmax
    real(dp), intent(out) :: multipoles((mmax+1)**2, params%nsph)
    real(dp), intent(in) :: phi_cav(constants % ncav)

    !call multipole_electrostatics_0(params, constants, workspace, &
    !    & multipoles, mmax, phi_cav, ddx_error)

end subroutine esp_fit

subroutine esp_matvec(params, constants, workspace, &
        & x, y, mmax, eps, ddx_error)
    implicit none
    type(ddx_params_type), intent(in) :: params
    type(ddx_constants_type), intent(in) :: constants
    type(ddx_workspace_type), intent(inout) :: workspace
    integer, intent(in) :: mmax
    real(dp), intent(in) :: eps, x((mmax+1)**2, params%nsph)
    real(dp), intent(out) :: y((mmax+1)**2, params%nsph)
    type(ddx_error_type) :: ddx_error

    integer :: icav, info
    real(dp), allocatable :: phi_cav(:)

    allocate(phi_cav(constants % ncav), stat=info)
    if (info .ne. 0) then
        call update_error(ddx_error, "Allocation failed in esp_matvec!")
        return
    end if

    call multipole_electrostatics_0(params, constants, workspace, &
        & x, mmax, phi_cav, ddx_error)
    if (info .ne. 0) then
        call update_error(ddx_error, "multipole_electrostatics_0 " // &
            & "returned an error, exiting")
        return
    end if

    do icav = 1, constants % ncav
        phi_cav(icav) = phi_cav(icav)*constants % ui_cav(icav)
    end do

    call build_adj_phi(params, constants, workspace, phi_cav, &
        & mmax, y, ddx_error)
    if (info .ne. 0) then
        call update_error(ddx_error, "build_adj_phi" // &
            & "returned an error, exiting")
        return
    end if

    ! apply the regularization
    y(:,:) = y(:,:) + eps**2*x(:,:)

    deallocate(phi_cav, stat=info)
    if (info .ne. 0) then
        call update_error(ddx_error, "Deallocation failed in esp_matvec!")
    end if

end subroutine esp_matvec

subroutine esp_prec(params, constants, workspace, x, y, mmax, eps, &
        & rebuild, ddx_error)
    implicit none
    type(ddx_params_type), intent(in) :: params
    type(ddx_constants_type), intent(in) :: constants
    type(ddx_workspace_type), intent(inout) :: workspace
    integer, intent(in) :: mmax
    real(dp), intent(in) :: x((mmax+1)**2, params%nsph)
    real(dp), intent(out) :: y((mmax+1)**2, params%nsph)
    integer, intent(in) :: rebuild
    real(dp), intent(in) :: eps
    type(ddx_error_type), intent(inout) :: ddx_error

    integer :: isph, nbasis
    nbasis = (mmax+1)**2

    if (rebuild.eq.1) then
        call esp_prec_build(params, constants, workspace, mmax, eps, &
            & ddx_error)
        if (ddx_error % flag .ne. 0) then
            call update_error(ddx_error, "esp_prec_build error, exiting")
            return
        end if
    end if

    do isph = 1, params % nsph
        call dgemm("N", "N", nbasis, 1, nbasis, one, &
            & prec%inverse_block_diagonal(:, :, isph), &
            & nbasis, x(:,isph), nbasis, zero, y(:,isph), nbasis)
    end do

end subroutine esp_prec

end module ddx_esp
