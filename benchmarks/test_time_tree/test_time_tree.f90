PROGRAM test_time_tree
    USE test_forces_mod
    USE octree_mod
    USE initial_values_mod
    IMPLICIT NONE

    INTEGER, PARAMETER :: pf  = SELECTED_REAL_KIND(15, 307)
    INTEGER :: file_mono = 13, file_quad = 14, file_octu = 15

    CHARACTER(LEN=100) :: out_dir
    INTEGER :: tests, test, N_idx, N
    INTEGER, ALLOCATABLE :: Nlist(:)

    REAL(pf), ALLOCATABLE :: m(:), qs(:,:), ps(:,:)
    CLASS(OctreeType), ALLOCATABLE :: tree
    REAL(pf) :: mean

    ! out_dir = "out/test_time_tree_plummer/"
    out_dir = "out/test_time_tree_hernquist/"
    CALL SYSTEM("mkdir -p "//TRIM(out_dir))
    
    OPEN(file_mono, file = TRIM(out_dir)//"monopole.txt", status="replace")
    OPEN(file_quad, file = TRIM(out_dir)//"quadrupole.txt", status="replace")
    OPEN(file_octu, file = TRIM(out_dir)//"octupole.txt", status="replace")

    tests = 20

    CALL log_list(1000, 1000000, 20, Nlist)
    print *, "Nlist:", Nlist

    DO N_idx = 1, SIZE(Nlist)
        N = Nlist(N_idx)
        print *, N

        ALLOCATE(m(N), qs(3,N), ps(3,N))

        do test = 1, tests
            ! CALL generate_initial_values(N, m, qs, ps, &
            !     7.685706306597839_pf, & ! size_qs
            !     0.0_pf,  & ! size_ps
            !     .TRUE.,  & ! normalized
            !     .FALSE., & ! 2d
            !     "plummer", & ! mass density profile
            !     [1.0_pf, 0.5890486225480862_pf] & ! profile parameters
            ! )
            CALL generate_initial_values(N, m, qs, ps, &
                10.0_pf / 3.0_pf, & ! size_qs
                0.0_pf,  & ! size_ps
                .TRUE.,  & ! normalized
                .FALSE., & ! 2d
                "hernquist", & ! mass density profile
                [1.0_pf, 1.0_pf/3.0_pf] & ! profile parameters
            )
            
            ALLOCATE(tree)
                CALL tree % pre_init(m, 10)
                CALL tree % init(qs(1,:), qs(2,:), qs(3,:))
                WRITE(file_mono, *) N, tree % time_basic, tree % time_multipole, tree % time_construct, tree % time_group
            DEALLOCATE(tree)

            ALLOCATE(tree)
                CALL tree % pre_init(m, 11)
                CALL tree % init(qs(1,:), qs(2,:), qs(3,:))
                WRITE(file_quad, *) N, tree % time_basic, tree % time_multipole, tree % time_construct, tree % time_group
            DEALLOCATE(tree)

            ALLOCATE(tree)
                CALL tree % pre_init(m, 12)
                CALL tree % init(qs(1,:), qs(2,:), qs(3,:))
                WRITE(file_octu, *) N, tree % time_basic, tree % time_multipole, tree % time_construct, tree % time_group
            DEALLOCATE(tree)
        END DO

        DEALLOCATE(m, qs, ps)
    END DO

    CLOSE(file_mono)
    CLOSE(file_quad)
    CLOSE(file_octu)
END PROGRAM
