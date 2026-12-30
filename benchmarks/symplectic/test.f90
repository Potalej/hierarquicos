PROGRAM forces_time_and_error
    USE octree_mod
    USE omp_lib
    USE initial_values_mod
    USE direct_forces_mod
    IMPLICIT NONE

    INTEGER, PARAMETER :: pf  = SELECTED_REAL_KIND(15, 307)
    INTEGER :: file = 13

    CHARACTER(LEN=100) :: out_dir
    REAL(pf), ALLOCATABLE :: thetas(:)
    REAL(pf) :: eps2
    INTEGER :: nt, tests, nt_df
    INTEGER, ALLOCATABLE :: Nlist(:)
    LOGICAL :: eval_df
    INTEGER :: N_index, N, tests_index, theta_index
    REAL(pf), ALLOCATABLE :: difs(:)

    REAL(pf), ALLOCATABLE :: qs(:,:), ps(:,:), ms(:)

    REAL(pf) :: error

    out_dir = "out/testing/"
    CALL SYSTEM("mkdir -p "//TRIM(out_dir))

    nt = 40
    nt_df = nt
    tests = 2

    ALLOCATE(thetas(5))
    thetas = [0.0_pf, 0.25_pf, 0.5_pf, 0.75_pf, 1.0_pf]
    ! ALLOCATE(thetas(1))
    ! thetas(1) = 1.0_pf

    ! ALLOCATE(thetas(1))
    ! thetas = [-1]

    ! CALL uniform_list(1000, 10000, 500, Nlist)
    CALL log_list(1024, 16384, 5, Nlist)
    
    OPEN(file, file = TRIM(out_dir)//"final_test_dehnen_mono.txt", status="replace")

    DO N_index = 1, SIZE(Nlist)
        N = Nlist(N_index)
        ALLOCATE(ms(N), qs(3,N), ps(3,N))
        ALLOCATE(difs(N * (N-1)/2))

        DO tests_index = 1, tests

            CALL generate_initial_values(N, ms, qs, ps, &
                7.685706306597839_pf, & ! size_qs
                0.0_pf,  & ! size_ps
                .TRUE.,  & ! normalized
                .FALSE., & ! 2d
                "plummer", & ! mass density profile
                (/1.0_pf, 0.5890486225480862_pf /) & ! profile parameters
            )

            DO theta_index = 1, SIZE(thetas)
                CALL test_symplectic(N, ms, qs, 1.0_pf * 1e-7, 1, 20, thetas(theta_index), difs)
                ! error = NORM2(difs) / SQRT(1.0_pf * SIZE(difs))
                error = SUM(difs) / SIZE(difs)
                print *, N, error, thetas(theta_index), tests_index
                WRITE(file,*) N, 20, thetas(theta_index), error
            END DO

        END DO
        
        DEALLOCATE(difs)
        DEALLOCATE(ms, qs, ps)
    END DO

    CLOSE(file)
CONTAINS

SUBROUTINE forces_calc (m, qs, method, theta, forces)
    REAL(pf), INTENT(IN) :: m(:), qs(:,:), theta
    INTEGER,  INTENT(IN) :: method
    REAL(pf), INTENT(OUT) :: forces(:,:)
    INTEGER :: nt = 20
    CLASS(OctreeType), ALLOCATABLE :: tree
    
    INTEGER :: p
    REAL(pf) :: eps = 0.01_pf, eps2

    eps2 = eps**2

    IF (method .NE. 0) THEN
        ALLOCATE(tree)
        CALL tree % pre_init(m, method)
        CALL tree % init(qs(1,:), qs(2,:), qs(3,:))
    ENDIF

    SELECT CASE (method)
        CASE (0)
            forces = compute_forces_direct(m, qs(1,:), qs(2,:), qs(3,:), 1.0_pf, eps2, nt)
        CASE (10, 11, 12)
            !$OMP PARALLEL DO NUM_THREADS(nt) PRIVATE(p) SHARED(forces, theta, eps2,N)
            DO p = 1, N
                forces(:,p) = tree % forces(p, theta**2, 1.0_pf, eps2)
            END DO
            !$OMP END PARALLEL DO
        CASE (20, 21, 22)
            CALL tree % dehnen_eval(theta**2, eps2, 1.0_pf, forces, nt)
        CASE (30, 31, 32)
            CALL tree % forces_groups(theta**2, 1.0_pf, eps2, forces, nt)
    END SELECT

    IF (method > 0) DEALLOCATE(tree)

END SUBROUTINE

SUBROUTINE test_symplectic (N, m, qs, dx, dim, method, theta, difs)
    INTEGER,  INTENT(IN) :: N
    REAL(pf), INTENT(IN) :: m(N), qs(3,N), dx
    INTEGER,  INTENT(IN) :: dim, method
    REAL(pf), INTENT(IN) :: theta
    REAL(pf), INTENT(OUT) :: difs(:)
    INTEGER  :: a, b
    REAL(pf) :: f0(3,N), f1(3,N)
    REAL(pf) :: qs0(3,N), q(3,N)
    REAL(pf) :: der(N,N)
    INTEGER  :: count

    qs0 = qs

    ! CALL forces_calc(m, qs0, method, theta, f0)

    !$OMP PARALLEL DO DEFAULT(NONE) PRIVATE(a, q, f0, f1) SHARED( qs0, dim, dx, m, method, theta, der) &
    !$OMP NUM_THREADS(20)
    DO a = 1, N
        q = qs0
        
        q(dim,a) = qs0(dim,a) + dx
        CALL forces_calc(m, q, method, theta, f1)

        q(dim,a) = qs0(dim,a) - dx
        CALL forces_calc(m, q, method, theta, f0)

        der(a,:) = (f1(dim,:) - f0(dim,:))/(2.0_pf * dx)
        ! der(a,:) = (f1(dim,:) - f0(dim,:))/(dx)
    END DO
    !$OMP END PARALLEL DO

    count = 0
    !$OMP PARALLEL DO PRIVATE(a, b, count) SHARED(difs, der) NUM_THREADS(10)
    DO a = 1, N
        DO b = 2, a - 1
            count = (a-1)*(a-2)/2 + b
            difs(count) = ABS(der(a,b) - der(b,a))
        END DO
    END DO
    !$OMP END PARALLEL DO
END SUBROUTINE

SUBROUTINE uniform_list (Nmin, Nmax, Nstep, Nlist)
    INTEGER, INTENT(IN) :: Nmin, Nmax, Nstep
    INTEGER, ALLOCATABLE, INTENT(OUT) :: Nlist(:)
    INTEGER :: qntt, N, i

    qntt = 0
    DO N = Nmin, Nmax, Nstep
        qntt = qntt + 1
    END DO
    ALLOCATE(Nlist(qntt))
    i = 1
    DO N = Nmin, Nmax, Nstep
        Nlist(i) = N
        i = i + 1
    END DO
END SUBROUTINE

SUBROUTINE log_list (Nmin, Nmax, qntt, Nlist)
    INTEGER, INTENT(IN) :: Nmin, Nmax, qntt
    INTEGER, ALLOCATABLE, INTENT(OUT) :: Nlist(:)
    DOUBLE PRECISION :: logmin, logmax, dlog
    INTEGER :: i

    ALLOCATE(Nlist(qntt))

    IF (qntt == 1) THEN
        Nlist(1) = Nmin
        RETURN
    END IF

    logmin = LOG10(DBLE(Nmin))
    logmax = LOG10(DBLE(Nmax))
    dlog   = (logmax - logmin) / DBLE(qntt - 1)

    DO i = 1, qntt
        Nlist(i) = NINT(10.0D0**(logmin + DBLE(i - 1) * dlog))
    END DO

    ! Garante os extremos exatos, sem erro de arredondamento
    Nlist(1)    = Nmin
    Nlist(qntt) = Nmax
END SUBROUTINE

END PROGRAM