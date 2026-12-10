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

! A modern take on the solvers
! TODO: move it were appropriate
type ddx_solver_context_type
    type(ddx_params_type) :: params
    type(ddx_constants_type) :: constants
    type(ddx_workspace_type) :: workspace
    integer :: mmax
    real(dp) :: eps
end type ddx_solver_context_type

interface
    subroutine matvec_interface(context, n, x, y, ddx_error)
        import :: ddx_solver_context_type, ddx_error_type, dp
        type(ddx_solver_context_type), intent(inout) :: context
        integer, intent(in) :: n
        real(dp), intent(in), target :: x(n)
        real(dp), intent(out), target :: y(n)
        type(ddx_error_type), intent(inout) :: ddx_error
    end subroutine matvec_interface
end interface

contains

subroutine esp_fit(params, constants, workspace, multipoles, mmax, &
        & phi_cav, eps, ddx_error)
    implicit none
    type(ddx_params_type), intent(in) :: params
    type(ddx_constants_type), intent(in) :: constants
    type(ddx_workspace_type), intent(inout) :: workspace
    integer, intent(in) :: mmax
    real(dp), intent(out) :: multipoles((mmax+1)**2, params%nsph)
    real(dp), intent(in) :: phi_cav(constants % ncav), eps
    type(ddx_error_type), intent(inout) :: ddx_error

    type(ddx_solver_context_type) :: context
    real(dp), allocatable :: tmp_cav(:), rhs(:,:)
    integer :: info, icav, nbasis, n
    real(dp), parameter :: tol = 1e-5

    nbasis = (mmax+1)**2
    n = nbasis * params % nsph

    allocate(tmp_cav(constants % ncav), rhs(nbasis, params % nsph), &
        & stat=info)
    if (info .ne. 0) then
        call update_error(ddx_error, &
            & "Allocation failed in esp_fit")
        return
    end if

    do icav = 1, constants % ncav
        tmp_cav(icav) = constants % ui_cav(icav) * phi_cav(icav)
    end do

    call build_adj_phi(params, constants, workspace, tmp_cav, &
        & mmax, rhs, ddx_error)

    context % params = params
    context % constants = constants
    context % workspace = workspace
    context % mmax = mmax
    context % eps = eps

    multipoles(:,:) = zero

    call conjugate_gradient(esp_matvec_wrapper, context, n, &
        & multipoles, rhs, tol, ddx_error) !, esp_prec_wrapper) !TODO

    deallocate(tmp_cav, rhs, stat=info)
    if (info .ne. 0) then
        call update_error(ddx_error, &
            & "Deallocation failed in esp_fit")
        return
    end if

end subroutine esp_fit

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
    end if
    prec % inverse_block_diagonal(:, :, :) = zero

    allocate(vscales(nbasis**2), vscales_rel(nbasis**2), &
        & v4pi2lp1(mmax+1), probe_multipole(nbasis), &
        & fmm_work((mmax+1)**2+3*mmax), stat=info)
    if (info .ne. 0) then
        call update_error(ddx_error, &
            & 'Allocation failed in esp_prec_build!')
        return
    end if
    call ylmscale(mmax, vscales, v4pi2lp1, vscales_rel)

    do isph = 1, params % nsph
        do icav = 1, constants % ncav
            c(:) = constants % ccav(:, icav) - params % csph(:, isph)
            do lm = 1, nbasis
                probe_multipole(:) = zero
                probe_multipole(lm) = one
                call fmm_m2p(c, one, mmax, vscales_rel, one, &
                    & probe_multipole, zero, tmp_phi)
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

subroutine esp_matvec_wrapper(context, n, x, y, ddx_error)
    implicit none
    type(ddx_solver_context_type), intent(inout) :: context
    integer, intent(in) :: n
    real(dp), intent(in), target :: x(n)
    real(dp), intent(out), target :: y(n)
    type(ddx_error_type), intent(inout) :: ddx_error

    !real(dp), pointer :: x_rank2(:,:), y_rank2(:,:)
    integer :: nsph, nbasis

    nbasis = (context%mmax+1)**2
    nsph = context%params%nsph

    if (n.ne.nbasis*nsph) then
        call update_error(ddx_error, &
            & "Inconsistent sizes in esp_matvec_wrapper")
        return
    end if

    !x_rank2(1:nbasis,1:nsph) => x(1:n)
    !y_rank2(1:nbasis,1:nsph) => y(1:n)

    call esp_matvec(context%params, context%constants, &
        & context%workspace, x, y, context%mmax, &
        & context%eps, ddx_error)

end subroutine esp_matvec_wrapper

subroutine esp_matvec(params, constants, workspace, &
        & x, y, mmax, eps, ddx_error)
    implicit none
    type(ddx_params_type), intent(in) :: params
    type(ddx_constants_type), intent(in) :: constants
    type(ddx_workspace_type), intent(inout) :: workspace
    integer, intent(in) :: mmax
    real(dp), intent(in) :: eps, x((mmax+1)**2, params%nsph)
    real(dp), intent(out) :: y((mmax+1)**2, params%nsph)
    type(ddx_error_type), intent(inout) :: ddx_error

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

subroutine conjugate_gradient(matvec, context, n, x, rhs, tol, &
        & ddx_error, prec)
    implicit none
    procedure(matvec_interface) :: matvec
    procedure(matvec_interface), optional :: prec
    type(ddx_solver_context_type), intent(inout) :: context
    integer, intent(in) :: n
    real(dp), intent(inout) :: x(n)
    real(dp), intent(in) :: rhs(n), tol
    type(ddx_error_type), intent(inout) :: ddx_error

    logical :: do_prec, done
    real(dp), allocatable :: r(:), p(:), r_new(:), p_new(:), x_new(:), &
        & z(:), z_new(:)
    real(dp) :: norm, alpha, beta
    integer :: info, it

    do_prec = present(prec)
    done = .false.

    allocate(r(n), p(n), r_new(n), p_new(n), x_new(n), stat=info)
    if (info .ne. 0) then
        call update_error(ddx_error, &
            & "Allocation failed in conjugate_gradient")
        return
    end if
    if (do_prec) then
        allocate(z(n), z_new(n), stat=info)
        if (info .ne. 0) then
            call update_error(ddx_error, &
                & "Allocation failed in conjugate_gradient")
            return
        end if
    end if

    ! initial r
    ! r = rhs - A x
    call matvec(context, n, x, x_new, ddx_error)
    r(:) = rhs(:) - x_new(:)

    ! check if the guess is already good
    norm = sqrt(dot_product(r, r))
    if (norm.le.tol) then
        x(:) = x_new(:)
        done = .true.
    end if

    ! initial p
    ! p := r
    ! p := M^-1 r (if preconditioned)
    if (do_prec) then
        call prec(context, n, r, z, ddx_error)
        p(:) = z(:)
    else
        p(:) = r(:)
    end if

    it = 0
    do while (.not.done)
        ! find step alpha

        ! alpha := r^T r / (p^T A p)
        ! alpha := r^T z / (p^T A p) (if preconditioned)
        call matvec(context, n, p, x_new, ddx_error)
        if (do_prec) then
            alpha = dot_product(r, z)
        else
            alpha = dot_product(r, r)
        end if
        alpha = alpha/dot_product(x_new, p)

        ! updates
        ! r_new := r - alpha A p
        r_new(:) = r(:) - alpha*x_new(:)
        ! x_new := x - alpha p
        x_new(:) = x(:) + alpha*p(:)

        ! check convergence
        norm = sqrt(dot_product(r_new, r_new))
        if (norm.le.tol) then
            done = .true.
        end if

        ! find conjugate step beta
        ! beta := r_new^T r_new / (r^T r)
        ! beta := r_new^T z_new / (r^T z) (if preconditioned)
        if (do_prec) then
            call prec(context, n, r_new, z, ddx_error)
            beta = dot_product(r_new, z_new)
            beta = beta/dot_product(r, z)
        else
            beta = dot_product(r_new, r_new)
            beta = beta/dot_product(r, r)
        end if

        ! update conjugate direction
        ! p_new := r_new + beta * p
        ! p_new := z_new + beta * p (if preconditioned)
        if (do_prec) then
            p_new(:) = z_new(:) + beta*p(:)
        else
            p_new(:) = r_new(:) + beta*p(:)
        end if

        ! next iteration
        it = it + 1
        p(:) = p_new(:)
        r(:) = r_new(:)
        x(:) = x_new(:)
        if (do_prec) z(:) = z_new(:)
    end do

    ! free the temporaries
    deallocate(r, p, r_new, p_new, x_new, stat=info)
    if (info .ne. 0) then
        call update_error(ddx_error, &
            & "Deallocation failed in conjugate_gradient")
        return
    end if
    if (do_prec) then
        deallocate(z, z_new, stat=info)
        if (info .ne. 0) then
            call update_error(ddx_error, &
                & "Deallocation failed in conjugate_gradient")
            return
        end if
    end if

end subroutine conjugate_gradient

end module ddx_esp
