! legacy_h5_to_hdf5: convert a LOGS directory written by the older
! "mesa-logs-binary-v1" converter (mesa_logs_binary.zip: HDF5 files with
! data_names / data_vals, profiles still named profile<N>.data, headers lost)
! to the HDF5 layout of src/hdf5_logs.f90, in place.
!
!   legacy_h5_to_hdf5 <LOGS dir>
!
! - data and column names are copied unchanged (each new file is read back
!   and compared bit for bit before the old one is deleted)
! - column_is_int: from the names of MESA's integer columns (history.f90 /
!   profile_getval.f90)
! - profile header: model_number from profiles.index, num_zones from the old
!   file, and the items MESA writes from the same variable as the history
!   column of that name (star_age, time_step, star_mass, ...), taken from the
!   last history row with that model number.  The other header items were
!   lost by the old converter and are not invented.

      program legacy_h5_to_hdf5

      use h5logs_io

      implicit none

      ! profile header items equal to the history column of the same name
      integer, parameter :: n_restore = 13
      character (len=32), parameter :: restore_names(n_restore) = [character(len=32) :: &
         'star_age', 'time_step', 'center_h1', 'center_he4', 'center_c12', &
         'center_o16', 'center_ne20', 'star_mass', 'he_core_mass', 'co_core_mass', &
         'fe_core_mass', 'neutron_rich_core_mass', 'kh_timescale']

      character (len=4096) :: logs, fname, oldname
      character (len=256), allocatable :: hnames(:), pnames(:)
      real(dp), allocatable :: hvals(:,:), pvals(:,:)
      integer :: ierr, iu, ios, nidx, k, hnc, hnr, pnc, pnr, nz, ih_model, row, j, c, nmissing
      integer, allocatable :: model_numbers(:), priorities(:), profile_numbers(:), is_int(:), restore_col(:)
      integer(HID_T) :: fid
      logical :: exists

      if (command_argument_count() /= 1) then
         write(*,'(a)') 'usage: legacy_h5_to_hdf5 <LOGS dir>'
         stop 2
      end if
      call get_command_argument(1, logs)
      call h5open_f(ierr)

      ! ---- history
      oldname = trim(logs)//'/history.h5'
      inquire(file=trim(logs)//'/history.data', exist=exists)
      if (exists) oldname = trim(logs)//'/history.data'
      call read_legacy(oldname, hnames, hvals, hnc, hnr, nz)
      if (hnc <= 0) stop 1
      allocate(is_int(hnc))
      do j = 1, hnc
         is_int(j) = merge(1, 0, history_int_column(hnames(j)))
      end do
      fname = trim(logs)//'/history.h5.new'
      call create_file(fname, fid, ierr)
      if (ierr == 0) call write_table(fid, hnames, is_int, hvals, hnc, hnr, .true., ierr)
      call h5fclose_f(fid, ios)
      if (ierr /= 0) stop 1
      call verify(fname, hnames, hvals, hnc, hnr)
      call execute_command_line('rm -f "'//trim(logs)//'/history.data"; mv -f "'// &
         trim(fname)//'" "'//trim(logs)//'/history.h5"')
      deallocate(is_int)

      ih_model = find_col(hnames, hnc, 'model_number')
      allocate(restore_col(n_restore))
      do j = 1, n_restore
         restore_col(j) = find_col(hnames, hnc, restore_names(j))
      end do

      ! ---- profiles listed in profiles.index
      open(newunit=iu, file=trim(logs)//'/profiles.index', status='old', action='read', iostat=ios)
      if (ios /= 0) then
         write(*,'(a)') 'no profiles.index in '//trim(logs)
         stop 1
      end if
      read(iu, *) nidx
      allocate(model_numbers(nidx), priorities(nidx), profile_numbers(nidx))
      do k = 1, nidx
         read(iu, *) model_numbers(k), priorities(k), profile_numbers(k)
      end do
      close(iu)

      nmissing = 0
      do k = 1, nidx
         write(oldname,'(a,i0,a)') trim(logs)//'/profile', profile_numbers(k), '.data'
         write(fname,'(a,i0,a)') trim(logs)//'/profile', profile_numbers(k), '.h5'
         inquire(file=trim(oldname), exist=exists)
         if (.not. exists) then
            inquire(file=trim(fname), exist=exists)
            if (.not. exists) write(*,'(a)') 'missing '//trim(oldname)
            cycle   ! already converted
         end if
         call read_legacy(oldname, pnames, pvals, pnc, pnr, nz)
         if (pnc <= 0) stop 1
         allocate(is_int(pnc))
         do j = 1, pnc
            is_int(j) = merge(1, 0, profile_int_column(pnames(j)))
         end do

         ! last history row of this model
         row = 0
         if (ih_model > 0) then
            do j = hnr, 1, -1
               if (nint(hvals(ih_model, j)) == model_numbers(k)) then
                  row = j
                  exit
               end if
            end do
         end if
         if (row == 0) nmissing = nmissing + 1

         call create_file(fname, fid, ierr)
         if (ierr == 0) then
            call attr_int(fid, 'model_number', model_numbers(k), ierr)
            if (nz < 0) nz = pnr
            call attr_int(fid, 'num_zones', nz, ierr)
            if (row > 0) then
               do j = 1, n_restore
                  c = restore_col(j)
                  if (c > 0) call attr_dbl(fid, restore_names(j), hvals(c, row), ierr)
               end do
            end if
            if (ierr == 0) call write_table(fid, pnames, is_int, pvals, pnc, pnr, .false., ierr)
         end if
         call h5fclose_f(fid, ios)
         if (ierr /= 0) then
            write(*,'(a)') 'failed writing '//trim(fname)
            stop 1
         end if
         call verify(fname, pnames, pvals, pnc, pnr)
         call execute_command_line('rm -f "'//trim(oldname)//'"')
         deallocate(is_int)
      end do

      if (nmissing > 0) write(*,'(a,i0,a)') 'warning: ', nmissing, &
         ' profiles have no history row with their model number (only model_number/num_zones in header)'
      write(*,'(a,i0,a)') 'converted history + ', nidx, ' profiles in '//trim(logs)

      contains


      subroutine read_legacy(fname, names, vals, nc, nr, num_zones)
         character (len=*), intent(in) :: fname
         character (len=256), allocatable, intent(inout) :: names(:)
         real(dp), allocatable, intent(inout) :: vals(:,:)
         integer, intent(out) :: nc, nr, num_zones
         call read_table(fname, 'data_names', 'data_vals', names, vals, nc, nr, num_zones)
      end subroutine read_legacy


      ! names dataset + 2D values (C shape rows x columns = Fortran columns x rows)
      subroutine read_table(fname, names_ds, vals_ds, names, vals, nc, nr, num_zones)
         character (len=*), intent(in) :: fname, names_ds, vals_ds
         character (len=256), allocatable, intent(inout) :: names(:)
         real(dp), allocatable, intent(inout) :: vals(:,:)
         integer, intent(out) :: nc, nr, num_zones
         integer(HID_T) :: fid, did, sid, tid, aid
         integer(HSIZE_T) :: d1(1), m1(1), d2(2), m2(2)
         integer(SIZE_T) :: sz
         character (len=:), allocatable :: buf(:)
         integer :: rank, ierr, j
         integer(int64) :: nz8
         logical :: exists

         nc = -1
         nr = 0
         num_zones = -1
         call h5fopen_f(trim(fname), H5F_ACC_RDONLY_F, fid, ierr)
         if (ierr /= 0) then
            write(*,'(a)') 'cannot open '//trim(fname)
            return
         end if
         call h5dopen_f(fid, names_ds, did, ierr)
         call h5dget_space_f(did, sid, ierr)
         call h5sget_simple_extent_dims_f(sid, d1, m1, rank)
         call h5sclose_f(sid, ierr)
         nc = int(d1(1))
         call h5dget_type_f(did, tid, ierr)
         call h5tget_size_f(tid, sz, ierr)
         allocate(character(len=sz) :: buf(nc))
         call h5dread_f(did, tid, buf, d1, ierr)
         call h5tclose_f(tid, ierr)
         call h5dclose_f(did, ierr)
         if (allocated(names)) deallocate(names)
         allocate(names(nc))
         do j = 1, nc
            names(j) = strip_nul(buf(j))
         end do

         call h5dopen_f(fid, vals_ds, did, ierr)
         call h5dget_space_f(did, sid, ierr)
         call h5sget_simple_extent_dims_f(sid, d2, m2, rank)
         call h5sclose_f(sid, ierr)
         if (int(d2(1)) /= nc) then
            write(*,'(a)') 'column count mismatch in '//trim(fname)
            nc = -1
            return
         end if
         nr = int(d2(2))
         if (allocated(vals)) deallocate(vals)
         allocate(vals(nc, max(1, nr)))
         if (nr > 0) call h5dread_f(did, H5T_NATIVE_DOUBLE, vals(:, 1:nr), d2, ierr)
         call h5dclose_f(did, ierr)

         call h5aexists_f(fid, 'num_zones', exists, ierr)
         if (exists) then
            call h5aopen_f(fid, 'num_zones', aid, ierr)
            d1(1) = 1
            call h5aread_f(aid, H5T_STD_I64LE, nz8, d1, ierr)
            call h5aclose_f(aid, ierr)
            num_zones = int(nz8)
         end if
         call h5fclose_f(fid, ierr)
      end subroutine read_table


      ! read the new file back: names and every value must be identical
      subroutine verify(fname, names, vals, nc, nr)
         character (len=*), intent(in) :: fname
         character (len=256), intent(in) :: names(:)
         real(dp), intent(in) :: vals(:,:)
         integer, intent(in) :: nc, nr
         character (len=256), allocatable :: n2(:)
         real(dp), allocatable :: v2(:,:)
         integer :: nc2, nr2, nz2, j, r
         call read_table(fname, 'column_names', 'data', n2, v2, nc2, nr2, nz2)
         if (nc2 /= nc .or. nr2 /= nr) then
            write(*,'(a)') 'VERIFY FAILED (shape) '//trim(fname)
            stop 1
         end if
         do j = 1, nc
            if (trim(n2(j)) /= trim(names(j))) then
               write(*,'(a)') 'VERIFY FAILED (names) '//trim(fname)
               stop 1
            end if
         end do
         do r = 1, nr
            do j = 1, nc
               if (.not. (v2(j, r) == vals(j, r) .or. &
                  (v2(j, r) /= v2(j, r) .and. vals(j, r) /= vals(j, r)))) then
                  write(*,'(a)') 'VERIFY FAILED (values) '//trim(fname)
                  stop 1
               end if
            end do
         end do
      end subroutine verify


      integer function find_col(names, n, name)
         character (len=*), intent(in) :: names(:), name
         integer, intent(in) :: n
         integer :: j
         find_col = 0
         do j = 1, n
            if (trim(names(j)) == trim(name)) then
               find_col = j
               return
            end if
         end do
      end function find_col


      ! integer columns of MESA's history (star/private/history.f90 is_int_val)
      logical function history_int_column(name)
         character (len=*), intent(in) :: name
         select case (trim(name))
         case ('model_number', 'num_zones', 'zones', 'species', 'phase_of_evolution', &
               'num_retries', 'retries', 'num_iters', 'num_solver_iterations', &
               'burn_solver_maxsteps', 'co_core_k', 'cz_top_zone', 'cz_zone', &
               'diffusion_solver_iters', 'diffusion_solver_steps', 'fe_core_k', 'he_core_k', &
               'k_below_const_q', 'k_below_just_added', 'k_const_mass', &
               'k_for_test_CpT_absMdot_div_L', 'min_dr_div_cs_k', 'neutron_rich_core_k', &
               'num_hydro_merges', 'num_hydro_splits', 'one_core_k', 'photosphere_cell_k', &
               'rotation_solver_steps', 'RSP_num_periods', 'shock_k', 'TDC_num_cells', &
               'total_num_solver_calls_converged', 'total_num_solver_calls_failed', &
               'total_num_solver_calls_made', 'total_num_solver_iterations', &
               'total_num_solver_relax_calls_converged', 'total_num_solver_relax_calls_failed', &
               'total_num_solver_relax_calls_made', 'total_num_solver_relax_iterations', &
               'total_relax_step_attempts', 'total_relax_step_redos', 'total_relax_step_retries', &
               'total_relax_steps_finished', 'total_relax_steps_taken', 'total_step_attempts', &
               'total_step_redos', 'total_step_retries', 'total_steps_finished', 'total_steps_taken')
            history_int_column = .true.
         case default
            ! region columns: mix_type_N, mix_relr_type_N, burn_type_N, burn_relr_type_N
            history_int_column = &
               (index(name, 'mix_type_') == 1 .or. index(name, 'mix_relr_type_') == 1 .or. &
                index(name, 'burn_type_') == 1 .or. index(name, 'burn_relr_type_') == 1)
         end select
      end function history_int_column


      ! integer columns of MESA's profiles (star/private/profile_getval.f90 int_flag)
      logical function profile_int_column(name)
         character (len=*), intent(in) :: name
         select case (trim(name))
         case ('zone', 'k', 'mix_type', 'mixing_type', 'mlt_mixing_type', 'burn_num_iters', &
               'tdc_num_iters', 'total_energy_sign', 'dominant_isoA_for_thermohaline', &
               'dominant_isoZ_for_thermohaline')
            profile_int_column = .true.
         case default
            profile_int_column = .false.
         end select
      end function profile_int_column

      end program legacy_h5_to_hdf5
