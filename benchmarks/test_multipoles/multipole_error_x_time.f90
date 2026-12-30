PROGRAM test_multipoles_bigger_N
    USE test_forces_mod
    IMPLICIT NONE

    INTEGER, PARAMETER :: pf  = SELECTED_REAL_KIND(15, 307)

! Here I'll test the octree for a bigger N, going from 1e3 to 5e4 (parallel).
    CHARACTER(LEN=100) :: out_dir
    REAL(pf) :: thetas(4), eps
    INTEGER  :: number_of_threads, number_of_tests
    INTEGER  :: Nmin, Nmax, Nstep
    INTEGER, ALLOCATABLE :: Nlist(:)
    INTEGER  :: file = 13
    
    NAMELIST /preset/ number_of_threads, number_of_tests, thetas, eps, Nmin, Nmax, Nstep

    out_dir = "out/multipole_error_bhg_seq/"
    CALL SYSTEM("mkdir -p "//TRIM(out_dir))

    number_of_threads = 1
    number_of_tests = 10
    eps = 0.0_pf
    thetas = (/0.25_pf, 0.5_pf, 0.75_pf, 1.0_pf/)

    CALL log_list(1000, 100000, 10, Nlist)

    ! preset file
    OPEN(file, file=TRIM(out_dir)//"preset.nml")
    WRITE(file, nml=preset)
    CLOSE(file)

    ! tests
    print *, '# monopole'
    OPEN(file, file = TRIM(out_dir)//"test_monopole.txt", status="replace")
    CALL test_forces_time(Nlist, thetas, eps**2, number_of_tests, file, number_of_threads, 30, .TRUE., 30)
    CLOSE(file)

    print *, '# quadrupole'
    OPEN(file, file = TRIM(out_dir)//"test_quadrupole.txt", status="replace")
    CALL test_forces_time(Nlist, thetas, eps**2, number_of_tests, file, number_of_threads, 31, .TRUE., 30)
    CLOSE(file)

    print *, '# octupole'
    OPEN(file, file = TRIM(out_dir)//"test_octupole.txt", status="replace")
    CALL test_forces_time(Nlist, thetas, eps**2, number_of_tests, file, number_of_threads, 32, .TRUE., 30)
    CLOSE(file)

END PROGRAM