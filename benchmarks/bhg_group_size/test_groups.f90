PROGRAM test_groups
    USE test_forces_mod
    IMPLICIT NONE

    INTEGER, PARAMETER :: pf  = SELECTED_REAL_KIND(15, 307)
    INTEGER :: file = 13

    CHARACTER(LEN=100) :: out_dir
    REAL(pf), ALLOCATABLE :: thetas(:)
    REAL(pf) :: eps2
    INTEGER :: nt, tests
    INTEGER, ALLOCATABLE :: Nlist(:)
    LOGICAL :: eval_df
    INTEGER :: gs_list(5), gs, gs_ind

    out_dir = "out/"
    CALL SYSTEM("mkdir -p "//TRIM(out_dir))

    nt = 16
    eps2 = 0.0_pf**2
    eval_df = .TRUE.

    gs_list = [32, 48, 64, 80, 96]

    tests = 5
    ALLOCATE(thetas(4))
    thetas = [0.25_pf, 0.5_pf, 0.75_pf, 1.0_pf]

    ! CALL uniform_list(1000, 10000, 500, Nlist)
    CALL log_list(1000, 100000, 10, Nlist)
    print *, "Nlist:", Nlist

    DO gs_ind = 1, SIZE(gs_list)
        gs = gs_list(gs_ind)

        SELECT CASE (gs)
            CASE (32)
                out_dir = "out/32/"
            CASE (48)
                out_dir = "out/48/"
            CASE (64)
                out_dir = "out/64/"
            CASE (80)
                out_dir = "out/80/"
            CASE (96)
                out_dir = "out/96/"
        END SELECT
        CALL SYSTEM("mkdir -p "//TRIM(out_dir))

        print *, '# monopole'
        OPEN(file, file = TRIM(out_dir)//"bhg_test_multipoles_thetas_monopole.txt", status="replace")
            CALL test_forces_time(Nlist, thetas, eps2, tests, file, nt, 30, eval_df, nt, gs)
        CLOSE(file)

        print *, '# quadrupole'
        OPEN(file, file = TRIM(out_dir)//"bhg_test_multipoles_thetas_quadrupole.txt", status="replace")
            CALL test_forces_time(Nlist, thetas, eps2, tests, file, nt, 31, eval_df, nt, gs)
        CLOSE(file)

        print *, '# octupole'
        OPEN(file, file = TRIM(out_dir)//"bhg_test_multipoles_thetas_octupole.txt", status="replace")
            CALL test_forces_time(Nlist, thetas, eps2, tests, file, nt, 32, eval_df, nt, gs)
        CLOSE(file)
    END DO
END PROGRAM
