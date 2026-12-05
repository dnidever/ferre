module rbf_interpolation
! Radial basis function (RBF) interpolation on irregular (NODEFILE) grids.
!
! Selected with INTER=5. The node table is the NODEFILE coordinate list; node
! coordinates are normalized to [0,1] on each axis with the same box that FERRE
! uses for its search, multiplied by RBF_SCALE and RBF_EPSILON, and the
! interpolant is
!
!   F(x) = sum_j w_j phi(|x-x_j|) + sum_l c_l P_l(x)
!
! with a polynomial tail P of degree RBF_DEGREE, as in
! scipy.interpolate.RBFInterpolator. All records (spectra or PCA coefficients)
! share the same node weights, so for a request x FERRE solves
!
!   M b = [phi(|x-x_j|); P(x)],   M = [[A + s I, P], [P^T, 0]]
!
! and returns F(x) = sum_j b_j F_j. With RBF_NEIGHBORS=0 (global) M is factored
! once in double precision when the grid/options change. With RBF_NEIGHBORS=k>0
! a small system over the k nearest nodes is solved for every request.
!
! Records that are entirely zero (uncompressed grids) or nonfinite are
! excluded from the node set, as for the other sparse interpolation modes.
! The setup routine runs serially; evaluation is read-only and thread safe.
use iso_fortran_env, only: real64
use, intrinsic :: ieee_arithmetic
use share, only: dp, ndim, npix, n_p, f, f_access, &
                 rbf_kernel, rbf_epsilon, rbf_smooth, rbf_degree, rbf_neighbors, &
                 rbf_scale, rbf_maxdist, maxndim
use grid_geometry, only: axis_values, node_coordinates, grid_error
use quantized_grid, only: quantized_active
use sparse_interpolation, only: sparse_record
implicit none
private
public :: rbf_setup, rbf_reset, interpolate_rbf, rbf_kernel_code

integer, parameter :: wp = real64
integer, parameter :: k_linear=1, k_thin_plate=2, k_cubic=3, k_quintic=4, &
                      k_multiquadric=5, k_inverse_multiquadric=6, &
                      k_inverse_quadratic=7, k_gaussian=8

logical :: prepared = .false.
integer :: kernel = k_cubic, degree = 1, neighbors = 0
integer :: nnodes = 0            ! active (valid) nodes
integer :: nmono = 0             ! polynomial terms
integer :: nactive_axes = 0
integer, allocatable :: node_index(:)       ! active node -> record number
integer, allocatable :: active_axes(:)      ! axes with more than one coordinate
real(wp), allocatable :: y(:,:)             ! (ndim, nnodes) scaled coordinates
real(wp) :: lower(maxndim), span(maxndim), weight(maxndim)
real(wp) :: shift(maxndim), pscale(maxndim)
real(wp) :: smooth = 0._wp, maxdist = 0._wp
real(wp), allocatable :: lu(:,:)            ! global factorization
integer, allocatable :: pivots(:)
real(dp), allocatable :: cache(:,:)         ! records when not held in f
! saved options to decide when a new setup is needed
character(len=24) :: saved_kernel = ''
real(dp) :: saved_epsilon = -1, saved_smooth = -1, saved_scale(maxndim) = -1
integer :: saved_degree = -99, saved_neighbors = -1

contains

integer function rbf_kernel_code(name) result(code)
character(*), intent(in) :: name
character(len=len(name)) :: lowered
integer :: i
lowered = name
do i=1,len(lowered)
    if (lowered(i:i) >= 'A' .and. lowered(i:i) <= 'Z') &
        lowered(i:i) = achar(iachar(lowered(i:i))+32)
    if (lowered(i:i) == '-') lowered(i:i) = '_'
enddo
select case (trim(adjustl(lowered)))
case ('linear');                code = k_linear
case ('thin_plate', 'thin_plate_spline', 'tps'); code = k_thin_plate
case ('cubic');                 code = k_cubic
case ('quintic');               code = k_quintic
case ('multiquadric');          code = k_multiquadric
case ('inverse_multiquadric');  code = k_inverse_multiquadric
case ('inverse_quadratic');     code = k_inverse_quadratic
case ('gaussian');              code = k_gaussian
case default;                   code = 0
end select
end function

subroutine rbf_reset()
! Forget the current setup (called when a new grid is loaded).
prepared = .false.
if (allocated(node_index)) deallocate(node_index)
if (allocated(active_axes)) deallocate(active_axes)
if (allocated(y)) deallocate(y)
if (allocated(lu)) deallocate(lu)
if (allocated(pivots)) deallocate(pivots)
if (allocated(cache)) deallocate(cache)
nnodes = 0
end subroutine

subroutine rbf_setup()
! Validate RBF options, select valid nodes, and factor the global system.
real(dp) :: spectrum(npix)
logical :: valid
integer :: records, j, d, n, info, minimum_degree
character(len=16) :: text
if (prepared .and. trim(saved_kernel) == trim(rbf_kernel) .and. &
    saved_epsilon == rbf_epsilon .and. saved_smooth == rbf_smooth .and. &
    saved_degree == rbf_degree .and. saved_neighbors == rbf_neighbors .and. &
    all(saved_scale(1:ndim) == rbf_scale(1:ndim))) return
call rbf_reset()

kernel = rbf_kernel_code(rbf_kernel)
if (kernel == 0) call grid_error('Unknown RBF_KERNEL '//trim(rbf_kernel)// &
    ' (use linear, thin_plate, cubic, quintic, multiquadric,'// &
    ' inverse_multiquadric, inverse_quadratic or gaussian)')
if (.not.(rbf_epsilon > 0._dp) .or. .not.ieee_is_finite(rbf_epsilon)) &
    call grid_error('RBF_EPSILON must be positive')
if (.not.(rbf_smooth >= 0._dp) .or. .not.ieee_is_finite(rbf_smooth)) &
    call grid_error('RBF_SMOOTH must be >= 0')
if (any(.not.(rbf_scale(1:ndim) > 0._dp))) call grid_error('RBF_SCALE values must be positive')
if (rbf_degree < -1 .or. rbf_degree > 2) call grid_error('RBF_DEGREE must be -1, 0, 1 or 2')
if (rbf_neighbors < 0) call grid_error('RBF_NEIGHBORS must be >= 0')
select case (kernel)
case (k_linear, k_multiquadric); minimum_degree = 0
case (k_thin_plate, k_cubic);    minimum_degree = 1
case (k_quintic);                minimum_degree = 2
case default;                    minimum_degree = -1
end select
if (rbf_degree < minimum_degree) then
    write(text,'(i0)') minimum_degree
    call grid_error('RBF_DEGREE must be at least '//trim(text)//' for kernel '//trim(rbf_kernel))
endif
degree = rbf_degree
neighbors = rbf_neighbors
smooth = real(rbf_smooth, wp)
maxdist = real(rbf_maxdist, wp)

! Normalization box, identical to the one used for the search parameters.
nactive_axes = 0
do d=1,ndim
    lower(d) = real(axis_values(1,d), wp)
    span(d) = real(axis_values(n_p(d),d), wp) - lower(d)
    weight(d) = real(rbf_scale(d), wp)*real(rbf_epsilon, wp)
    if (n_p(d) > 1) nactive_axes = nactive_axes+1
enddo
allocate(active_axes(nactive_axes))
n = 0
do d=1,ndim
    if (n_p(d) > 1) then
        n = n+1
        active_axes(n) = d
    endif
enddo
select case (degree)
case (-1); nmono = 0
case (0);  nmono = 1
case (1);  nmono = 1+nactive_axes
case (2);  nmono = 1+nactive_axes+nactive_axes*(nactive_axes+1)/2
end select

! Keep only records that hold a usable spectrum.
records = size(node_coordinates,2)
allocate(node_index(records))
nnodes = 0
do j=1,records
    call sparse_record(j, spectrum, valid)
    if (.not.valid) cycle
    nnodes = nnodes+1
    node_index(nnodes) = j
enddo
if (nnodes == 0) call grid_error('RBF: no valid node spectra')
allocate(y(ndim,nnodes))
do j=1,nnodes
    y(:,j) = scaled(node_coordinates(:,node_index(j)))
enddo
! Center and scale the polynomial variables (does not change the interpolant).
do d=1,ndim
    shift(d) = .5_wp*(minval(y(d,:))+maxval(y(d,:)))
    pscale(d) = .5_wp*(maxval(y(d,:))-minval(y(d,:)))
    if (pscale(d) <= 0._wp) pscale(d) = 1._wp
enddo

if (neighbors > 0) then
    if (neighbors > nnodes) neighbors = nnodes
    if (neighbors <= nmono) call grid_error('RBF_NEIGHBORS must exceed the number of polynomial terms')
else
    if (nnodes <= nmono) call grid_error('RBF: too few nodes for the polynomial degree')
    n = nnodes+nmono
    allocate(lu(n,n), pivots(n))
    call build_matrix(node_list(nnodes), nnodes, lu)
    call lu_factor(lu, n, pivots, info)
    if (info /= 0) call grid_error('RBF system is singular; check for duplicate nodes, '// &
        'lower RBF_DEGREE, or set RBF_SMOOTH > 0')
    if (f_access /= 0 .or. quantized_active) then
        allocate(cache(npix,nnodes))
        do j=1,nnodes
            call sparse_record(node_index(j), cache(:,j), valid)
        enddo
    endif
endif

saved_kernel = rbf_kernel
saved_epsilon = rbf_epsilon
saved_smooth = rbf_smooth
saved_degree = rbf_degree
saved_neighbors = rbf_neighbors
saved_scale(1:ndim) = rbf_scale(1:ndim)
prepared = .true.
write(*,'(a,a,a,i0,a,i0,a,i0)') 'RBF interpolation: kernel=',trim(rbf_kernel), &
    ' degree=',degree,' nodes=',nnodes,' neighbors=',neighbors
end subroutine

function node_list(count) result(list)
integer, intent(in) :: count
integer :: list(count), i
do i=1,count
    list(i) = i
enddo
end function

function scaled(coordinates) result(point)
! Physical coordinates -> normalized [0,1] -> weighted RBF coordinates.
real(dp), intent(in) :: coordinates(ndim)
real(wp) :: point(ndim)
integer :: d
do d=1,ndim
    if (span(d) > 0._wp) then
        point(d) = (real(coordinates(d),wp)-lower(d))/span(d)*weight(d)
    else
        point(d) = 0._wp
    endif
enddo
end function

pure real(wp) function phi(r) result(value)
real(wp), intent(in) :: r
select case (kernel)
case (k_linear)
    value = -r
case (k_thin_plate)
    if (r > 0._wp) then
        value = r*r*log(r)
    else
        value = 0._wp
    endif
case (k_cubic)
    value = r**3
case (k_quintic)
    value = -r**5
case (k_multiquadric)
    value = -sqrt(1._wp+r*r)
case (k_inverse_multiquadric)
    value = 1._wp/sqrt(1._wp+r*r)
case (k_inverse_quadratic)
    value = 1._wp/(1._wp+r*r)
case default
    value = exp(-r*r)
end select
end function

pure subroutine monomials(point, values)
real(wp), intent(in) :: point(:)
real(wp), intent(out) :: values(:)
real(wp) :: z(size(active_axes))
integer :: i, j, k
if (nmono == 0) return
do i=1,nactive_axes
    z(i) = (point(active_axes(i))-shift(active_axes(i)))/pscale(active_axes(i))
enddo
values(1) = 1._wp
if (degree < 1) return
values(2:1+nactive_axes) = z
if (degree < 2) return
k = 1+nactive_axes
do i=1,nactive_axes
    do j=i,nactive_axes
        k = k+1
        values(k) = z(i)*z(j)
    enddo
enddo
end subroutine

subroutine build_matrix(list, count, matrix)
! Saddle-point matrix [[A + s I, P], [P^T, 0]] for the nodes in list.
integer, intent(in) :: list(count), count
real(wp), intent(out) :: matrix(count+nmono, count+nmono)
real(wp) :: values(max(nmono,1))
integer :: i, j
do j=1,count
    do i=1,j
        matrix(i,j) = phi(norm2(y(:,list(i))-y(:,list(j))))
        matrix(j,i) = matrix(i,j)
    enddo
    matrix(j,j) = matrix(j,j)+smooth
enddo
if (nmono > 0) then
    do j=1,count
        call monomials(y(:,list(j)), values)
        matrix(j,count+1:count+nmono) = values(1:nmono)
        matrix(count+1:count+nmono,j) = values(1:nmono)
    enddo
    matrix(count+1:,count+1:) = 0._wp
endif
end subroutine

subroutine interpolate_rbf(p, flux, valid)
! p holds normalized [0,1] coordinates, as for the other interpolation modes.
real(dp), intent(in) :: p(ndim)
real(dp), intent(out) :: flux(npix)
logical, intent(out) :: valid
real(wp) :: x(ndim), distance, nearest, tolerance
real(wp), allocatable :: rhs(:), matrix(:,:), best(:), accumulated(:)
real(dp) :: spectrum(npix)
integer, allocatable :: list(:), local_pivots(:)
integer :: j, d, n, info, closest, k, position
flux = 0._dp
valid = all(ieee_is_finite(p)) .and. prepared
if (.not.valid) return
if (any(p < 0._dp) .or. any(p > 1._dp)) then
    valid = .false.
    return
endif
do d=1,ndim
    x(d) = real(p(d),wp)*weight(d)
    if (span(d) <= 0._wp) x(d) = 0._wp
enddo

if (neighbors > 0) then
    k = neighbors
    allocate(list(k), best(k))
    best = huge(1._wp)
    list = 0
    ! Insertion into a sorted list of the k nearest nodes.
    do j=1,nnodes
        distance = norm2(x-y(:,j))
        if (distance >= best(k)) cycle
        position = k
        do while (position > 1)
            if (best(position-1) <= distance) exit
            best(position) = best(position-1)
            list(position) = list(position-1)
            position = position-1
        enddo
        best(position) = distance
        list(position) = j
    enddo
    nearest = best(1)
    closest = list(1)
else
    k = nnodes
    allocate(list(1), best(nnodes))
    do j=1,nnodes
        best(j) = norm2(x-y(:,j))
    enddo
    closest = minloc(best,1)
    nearest = best(closest)
endif

if (maxdist > 0._wp .and. nearest > maxdist) then
    valid = .false.
    return
endif
! An exact node request returns the stored record (the interpolant agrees there).
tolerance = 8._wp*real(epsilon(1._dp),wp)*max(1._wp,maxval(weight(1:ndim)))
if (smooth == 0._wp .and. nearest <= tolerance) then
    call node_spectrum(closest, flux, valid)
    return
endif

n = k+nmono
allocate(rhs(n), accumulated(npix))
do j=1,k
    rhs(j) = phi(best(j))
enddo
if (nmono > 0) call monomials(x, rhs(k+1:n))

if (neighbors > 0) then
    allocate(matrix(n,n), local_pivots(n))
    call build_matrix(list, k, matrix)
    call lu_factor(matrix, n, local_pivots, info)
    if (info /= 0) then
        valid = .false.
        return
    endif
    call lu_solve(matrix, n, local_pivots, rhs)
else
    call lu_solve(lu, n, pivots, rhs)
endif

accumulated = 0._wp
do j=1,k
    if (rhs(j) == 0._wp) cycle
    if (neighbors > 0) then
        call node_spectrum(list(j), spectrum, valid)
    else
        call node_spectrum(j, spectrum, valid)
    endif
    if (.not.valid) return
    accumulated = accumulated+rhs(j)*real(spectrum,wp)
enddo
flux = real(accumulated, dp)
valid = all(ieee_is_finite(flux))
end subroutine

subroutine node_spectrum(j, spectrum, valid)
integer, intent(in) :: j
real(dp), intent(out) :: spectrum(npix)
logical, intent(out) :: valid
valid = .true.
if (allocated(cache)) then
    spectrum = cache(:,j)
else if (f_access == 0 .and. .not.quantized_active) then
    spectrum = f(:,node_index(j))
else
    call sparse_record(node_index(j), spectrum, valid)
endif
end subroutine

subroutine lu_factor(a, n, piv, info)
! In-place LU factorization with partial pivoting (column oriented).
integer, intent(in) :: n
real(wp), intent(inout) :: a(n,n)
integer, intent(out) :: piv(n), info
real(wp) :: swap(n), largest, scale
integer :: i, j, k, p
info = 0
largest = maxval(abs(a))
if (largest == 0._wp) then
    info = 1
    return
endif
do k=1,n
    p = k-1+maxloc(abs(a(k:n,k)),1)
    piv(k) = p
    if (abs(a(p,k)) <= 1.e-13_wp*largest) then
        info = k
        return
    endif
    if (p /= k) then
        swap = a(k,:)
        a(k,:) = a(p,:)
        a(p,:) = swap
    endif
    scale = 1._wp/a(k,k)
    a(k+1:n,k) = a(k+1:n,k)*scale
    !$omp parallel do private(j,i) if (n-k > 256)
    do j=k+1,n
        if (a(k,j) == 0._wp) cycle
        do i=k+1,n
            a(i,j) = a(i,j)-a(i,k)*a(k,j)
        enddo
    enddo
    !$omp end parallel do
enddo
end subroutine

subroutine lu_solve(a, n, piv, b)
integer, intent(in) :: n, piv(n)
real(wp), intent(in) :: a(n,n)
real(wp), intent(inout) :: b(n)
real(wp) :: swap
integer :: i, k
do k=1,n
    if (piv(k) /= k) then
        swap = b(k)
        b(k) = b(piv(k))
        b(piv(k)) = swap
    endif
enddo
! Forward substitution with unit lower triangle (column oriented).
do k=1,n-1
    if (b(k) /= 0._wp) b(k+1:n) = b(k+1:n)-b(k)*a(k+1:n,k)
enddo
! Back substitution.
do k=n,1,-1
    b(k) = b(k)/a(k,k)
    if (k > 1) then
        do i=1,k-1
            b(i) = b(i)-b(k)*a(i,k)
        enddo
    endif
enddo
end subroutine

end module rbf_interpolation
