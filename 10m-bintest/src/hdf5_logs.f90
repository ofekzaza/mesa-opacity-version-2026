! ***********************************************************************
!
!   hdf5_logs: write MESA's history and profile logs as HDF5 instead of ASCII.
!
!   Lives in the work directory (src/), nothing in $MESA_DIR is modified.
!   run_star_extras.f90 calls three hooks:
!      extras_startup      -> hdf5_logs_startup
!      extras_finish_step  -> hdf5_logs_finish_step   (must be the last thing it does)
!      extras_after_evolve -> hdf5_logs_after_evolve
!
!   The values are not recomputed here: they come from MESA's own
!   get_data_for_history_columns / get_data_for_profile_columns, i.e. the same
!   routines that fill history.data and profile*.data.  The decision of when to
!   write uses MESA's own flags (need_to_update_history_now,
!   need_to_save_profiles_now, do_history_file, write_profiles_flag), so the
!   rows/profiles written are exactly the ones MESA would write in ASCII,
!   including the final profile + history row at normal termination,
!   profiles.index bookkeeping and restarts from photos.
!
!   Output (same names as MESA, with .h5 instead of .data):
!      LOGS/history.h5, LOGS/profile<N>.h5, LOGS/profiles.index (ASCII, as MESA),
!      <filename_for_profile_when_terminate with .h5>
!   Each .h5 file holds
!      data           float64 [rows, columns]  (history rows / profile zones)
!      column_names   string  [columns]
!      column_is_int  int32   [columns]        (1 where MESA writes an integer)
!   and the MESA header items as attributes of the root group.
!
!   Mode, from inlist controls x_character_ctrl(1):
!      'hdf5' or ''  : HDF5 only (MESA's ASCII history/profiles are not written)
!      'hdf5+ascii'  : both (used to validate the HDF5 output against the ASCII)
!      'ascii'       : stock MESA, this module does nothing
!
! ***********************************************************************

      module hdf5_logs

      use star_lib, only: star_ptr, get_data_for_history_columns, &
         num_standard_profile_columns, get_data_for_profile_columns
      use star_def
      use const_def, only: dp, msun, rsun, lsun
      use math_lib, only: math_backend
      use utils_lib, only: is_bad_num, mkdir, folder_exists
      use hdf5, only: HID_T, HSIZE_T, SIZE_T, &
         h5open_f, h5fcreate_f, h5fopen_f, h5fclose_f, &
         h5screate_f, h5screate_simple_f, h5sclose_f, h5sselect_hyperslab_f, &
         h5sget_simple_extent_dims_f, &
         h5dcreate_f, h5dopen_f, h5dclose_f, h5dwrite_f, h5dget_space_f, h5dset_extent_f, &
         h5acreate_f, h5awrite_f, h5aclose_f, h5aexists_f, &
         h5tcopy_f, h5tset_size_f, h5tset_strpad_f, h5tclose_f, &
         h5pcreate_f, h5pclose_f, h5pset_chunk_f, h5pset_attr_creation_order_f, &
         H5F_ACC_TRUNC_F, H5F_ACC_RDWR_F, H5S_SCALAR_F, H5S_UNLIMITED_F, H5S_SELECT_SET_F, &
         H5P_FILE_CREATE_F, H5P_DATASET_CREATE_F, &
         H5P_CRT_ORDER_TRACKED_F, H5P_CRT_ORDER_INDEXED_F, &
         H5T_NATIVE_DOUBLE, H5T_NATIVE_INTEGER, H5T_IEEE_F64LE, H5T_STD_I32LE, &
         H5T_FORTRAN_S1, H5T_STR_NULLPAD_F

      implicit none

      private
      public :: hdf5_logs_startup, hdf5_logs_finish_step, hdf5_logs_after_evolve

      integer, parameter :: mode_ascii = 0, mode_hdf5 = 1, mode_both = 2
      integer :: log_mode = mode_ascii

      ! from star/private/profile.f90 and star/job/run_star_support.f90
      integer, parameter :: delta_priority = 1
      integer, parameter :: terminate_priority = 3

      ! from star/private/profile_getval.f90 (profile column spec codes)
      integer, parameter :: idel = 10000
      integer, parameter :: add_abundances = idel
      integer, parameter :: add_log_abundances = add_abundances + 1
      integer, parameter :: category_offset = add_log_abundances + 1
      integer, parameter :: abundance_offset = category_offset + idel
      integer, parameter :: log_abundance_offset = abundance_offset + idel
      integer, parameter :: xadot_offset = log_abundance_offset + idel
      integer, parameter :: xaprev_offset = xadot_offset + idel
      integer, parameter :: ionization_offset = xaprev_offset + idel
      integer, parameter :: typical_charge_offset = ionization_offset + idel
      integer, parameter :: edv_offset = typical_charge_offset + idel
      integer, parameter :: extra_diffusion_factor_offset = edv_offset + idel
      integer, parameter :: v_rad_offset = extra_diffusion_factor_offset + idel
      integer, parameter :: log_g_rad_offset = v_rad_offset + idel
      integer, parameter :: log_concentration_offset = log_g_rad_offset + idel
      integer, parameter :: diffusion_dX_offset = log_concentration_offset + idel
      integer, parameter :: diffusion_D_offset = diffusion_dX_offset + idel
      integer, parameter :: raw_rate_offset = diffusion_D_offset + idel
      integer, parameter :: screened_rate_offset = raw_rate_offset + idel
      integer, parameter :: eps_nuc_rate_offset = screened_rate_offset + idel
      integer, parameter :: eps_neu_rate_offset = eps_nuc_rate_offset + idel

      ! target size of one history chunk (rows x columns x 8 bytes)
      integer, parameter :: history_chunk_bytes = 65536

      logical :: h5_is_open = .false.
      logical :: history_started = .false.
      integer :: history_ncols = 0

      logical :: termination_seen = .false.
      logical :: final_history_on = .false., final_profiles_on = .false.
      logical :: profile_when_terminate = .false.
      character (len=1000) :: profile_when_terminate_name = ''
      integer :: job_profile_model_number = -1111

      integer :: num_rows_written = 0, num_profiles_written = 0
      integer(8) :: clock_used = 0

      contains


      subroutine hdf5_logs_startup(id, restart, ierr)
         integer, intent(in) :: id
         logical, intent(in) :: restart
         integer, intent(out) :: ierr
         type (star_info), pointer :: s
         character (len=strlen) :: mode
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return

         mode = adjustl(s% x_character_ctrl(1))
         select case (trim(mode))
         case ('', 'hdf5')
            log_mode = mode_hdf5
         case ('hdf5+ascii')
            log_mode = mode_both
         case ('ascii')
            log_mode = mode_ascii
         case default
            write(*,'(a)') 'hdf5_logs: bad x_character_ctrl(1) = "' // trim(mode) // &
               '", use "hdf5", "hdf5+ascii" or "ascii"'
            ierr = -1
            return
         end select
         if (log_mode == mode_ascii) return

         if (.not. h5_is_open) then
            call h5open_f(ierr)
            if (ierr /= 0) then
               write(*,'(a)') 'hdf5_logs: h5open_f failed'
               return
            end if
            h5_is_open = .true.
         end if

         ! the terminate profile and job%profile_model_number profile are written by
         ! run_star_support outside star_finish_step, so take them over here
         profile_when_terminate = s% job% write_profile_when_terminate
         profile_when_terminate_name = s% job% filename_for_profile_when_terminate
         job_profile_model_number = s% job% profile_model_number
         if (log_mode == mode_hdf5) then
            s% job% write_profile_when_terminate = .false.
            s% job% profile_model_number = -1111
         end if

         if (log_mode == mode_hdf5) then
            write(*,'(a)') 'hdf5_logs: history/profiles are written as HDF5 (no ASCII)'
         else
            write(*,'(a)') 'hdf5_logs: history/profiles are written as HDF5 and ASCII'
         end if
      end subroutine hdf5_logs_startup


      ! call as the last statement of extras_finish_step, only when it is keep_going.
      ! extras_finish_step runs right before star_finish_step (which writes the ASCII
      ! logs), with MESA's write flags already set for this step.
      integer function hdf5_logs_finish_step(id) result(res)
         integer, intent(in) :: id
         type (star_info), pointer :: s
         integer :: ierr
         integer(8) :: t0
         res = keep_going
         if (log_mode == mode_ascii) return
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return
         call system_clock(t0)

         if (s% termination_code > 0 .or. s% result_reason /= result_reason_normal) then
            ! last step: run_star_support skips star_finish_step here and writes the
            ! final profile + history row in terminate_normal_evolve_loop instead
            ! (handled in hdf5_logs_after_evolve)
            termination_seen = .true.
            final_history_on = s% do_history_file
            final_profiles_on = s% write_profiles_flag
            if (log_mode == mode_hdf5) then
               s% do_history_file = .false.
               s% write_profiles_flag = .false.
            end if
         else
            ! do_saves: save_profile(id, 3) when model_number == job% profile_model_number
            if (s% model_number == job_profile_model_number .and. s% write_profiles_flag) &
               call save_profile_h5(s, terminate_priority)
            ! star_finish_step: profile first, then the history row
            if (s% need_to_save_profiles_now .and. s% write_profiles_flag) then
               call save_profile_h5(s, s% save_profiles_model_priority)
               if (log_mode == mode_hdf5) s% need_to_save_profiles_now = .false.
            end if
            if (s% need_to_update_history_now .and. s% do_history_file) then
               call write_history_row(s, ierr)
               if (ierr /= 0) then
                  write(*,'(a)') 'hdf5_logs: failed to write history row'
                  res = terminate
               end if
               if (log_mode == mode_hdf5) s% need_to_update_history_now = .false.
            end if
         end if

         call add_clock(t0)
      end function hdf5_logs_finish_step


      subroutine hdf5_logs_after_evolve(id, ierr)
         integer, intent(in) :: id
         integer, intent(out) :: ierr
         type (star_info), pointer :: s
         integer(8) :: t0, rate
         ierr = 0
         if (log_mode == mode_ascii) return
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return
         call system_clock(t0)

         ! result_reason is normal here only when terminate_normal_evolve_loop ran
         if (s% result_reason == result_reason_normal) then
            if (.not. termination_seen) then
               final_history_on = s% do_history_file
               final_profiles_on = s% write_profiles_flag
            end if
            ! same order as terminate_normal_evolve_loop
            if (final_profiles_on) call save_profile_h5(s, terminate_priority)
            if (final_history_on) then
               call write_history_row(s, ierr)
               if (ierr /= 0) write(*,'(a)') 'hdf5_logs: failed to write final history row'
            end if
            if (profile_when_terminate .and. len_trim(profile_when_terminate_name) > 0) &
               call write_profile_file(s, h5_name(profile_when_terminate_name), ierr)
            if (s% model_number == job_profile_model_number .and. final_profiles_on) &
               call save_profile_h5(s, terminate_priority)
         end if

         call add_clock(t0)
         call system_clock(count_rate=rate)
         write(*,'(a,i0,a,i0,a,f0.3,a)') 'hdf5_logs: wrote ', num_rows_written, &
            ' history rows and ', num_profiles_written, ' profiles in ', &
            dble(clock_used)/dble(rate), ' s'
         ierr = 0
      end subroutine hdf5_logs_after_evolve


      ! ------------------------------------------------------------------ history

      subroutine write_history_row(s, ierr)
         type (star_info), pointer :: s
         integer, intent(out) :: ierr
         logical :: need_to_set_before, first_model, exists, new_file
         integer :: n, j
         real(dp), allocatable :: row(:)
         character (len=strlen) :: fname

         need_to_set_before = s% need_to_set_history_names_etc
         first_model = s% doing_first_model_of_run

         call get_data_for_history_columns(s, ierr)
         if (ierr /= 0) return
         ! keep MESA's own ASCII writer behaving as if we had not been called
         if (log_mode == mode_both) s% need_to_set_history_names_etc = need_to_set_before

         n = s% number_of_history_columns
         allocate(row(n))
         do j = 1, n
            row(j) = s% history_values(j)
            if (.not. s% history_value_is_integer(j)) then
               if (is_bad_num(row(j))) row(j) = -1d99  ! history.f90 do_val
            end if
         end do

         call ensure_log_dir(s)
         fname = trim(s% log_directory) // '/' // trim(h5_name(s% star_history_name))
         inquire(file=trim(fname), exist=exists)

         ! history.f90 starts a new file (with header) on the first write of a run,
         ! and appends when restarting from a photo
         if (.not. history_started) then
            new_file = (.not. exists) .or. first_model .or. need_to_set_before
         else
            new_file = (n /= history_ncols)
         end if

         if (.not. new_file) then
            call append_row(fname, row, n, ierr)
            if (ierr /= 0) then
               call move_aside(fname, s% model_number)
               new_file = .true.
            end if
         end if
         if (new_file) then
            call create_history_file(s, fname, n, ierr)
            if (ierr /= 0) return
            call append_row(fname, row, n, ierr)
            if (ierr /= 0) return
         end if

         history_started = .true.
         history_ncols = n
         num_rows_written = num_rows_written + 1
      end subroutine write_history_row


      subroutine create_history_file(s, fname, n, ierr)
         type (star_info), pointer :: s
         character (len=*), intent(in) :: fname
         integer, intent(in) :: n
         integer, intent(out) :: ierr
         integer(HID_T) :: fid, sid, did, pid
         integer(HSIZE_T) :: dims(2), maxdims(2), chunk(2)
         integer :: num_extra, j, ierr2, is_int(n)
         character (len=maxlen_history_column_name), allocatable :: extra_names(:)
         real(dp), allocatable :: extra_vals(:)

         call create_file(fname, fid, ierr)
         if (ierr /= 0) return

         ! header, as in history.f90
         call attr_str(fid, 'version_number', version_number, ierr)
         call attr_str(fid, 'compiler', compiler_name, ierr)
         call attr_str(fid, 'build', compiler_version_name, ierr)
         call attr_str(fid, 'MESA_SDK_version', mesasdk_version_name, ierr)
         call attr_str(fid, 'math_backend', math_backend, ierr)
         call attr_str(fid, 'date', date, ierr)
         call attr_dbl(fid, 'burn_min1', s% burn_min1, ierr)
         call attr_dbl(fid, 'burn_min2', s% burn_min2, ierr)
         call attr_dbl(fid, 'msun', msun, ierr)
         call attr_dbl(fid, 'rsun', rsun, ierr)
         call attr_dbl(fid, 'lsun', lsun, ierr)
         num_extra = s% how_many_extra_history_header_items(s% id)
         if (num_extra > 0) then
            allocate(extra_names(num_extra), extra_vals(num_extra))
            extra_names = 'unknown'
            extra_vals = -1d99
            call s% data_for_extra_history_header_items( &
               s% id, num_extra, extra_names, extra_vals, ierr)
            if (ierr /= 0) then
               call h5fclose_f(fid, ierr2)
               return
            end if
            do j = 1, num_extra
               call attr_dbl(fid, extra_names(j), extra_vals(j), ierr)
            end do
         end if
         if (ierr /= 0) then
            call h5fclose_f(fid, ierr2)
            return
         end if

         do j = 1, n
            is_int(j) = merge(1, 0, s% history_value_is_integer(j))
         end do
         call write_columns_info(fid, s% history_names(1:n), is_int, n, ierr)
         if (ierr /= 0) then
            call h5fclose_f(fid, ierr2)
            return
         end if

         ! data: n columns x unlimited rows (rows x columns when read from C/python)
         dims = [int(n, HSIZE_T), 0_HSIZE_T]
         maxdims = [int(n, HSIZE_T), H5S_UNLIMITED_F]
         chunk = [int(n, HSIZE_T), int(max(1, history_chunk_bytes/(8*n)), HSIZE_T)]
         call h5screate_simple_f(2, dims, sid, ierr, maxdims)
         if (ierr == 0) then
            call h5pcreate_f(H5P_DATASET_CREATE_F, pid, ierr)
            if (ierr == 0) call h5pset_chunk_f(pid, 2, chunk, ierr)
            if (ierr == 0) call h5dcreate_f(fid, 'data', H5T_IEEE_F64LE, sid, did, ierr, dcpl_id=pid)
            if (ierr == 0) call h5dclose_f(did, ierr2)
            call h5pclose_f(pid, ierr2)
            call h5sclose_f(sid, ierr2)
         end if
         call h5fclose_f(fid, ierr2)
         if (ierr == 0) ierr = ierr2
      end subroutine create_history_file


      subroutine append_row(fname, row, n, ierr)
         character (len=*), intent(in) :: fname
         integer, intent(in) :: n
         real(dp), intent(in) :: row(n)
         integer, intent(out) :: ierr
         integer(HID_T) :: fid, did, fsp, msp
         integer(HSIZE_T) :: dims(2), maxdims(2), start(2), cnt(2)
         integer :: rank, ierr2

         call h5fopen_f(trim(fname), H5F_ACC_RDWR_F, fid, ierr)
         if (ierr /= 0) return
         call h5dopen_f(fid, 'data', did, ierr)
         if (ierr /= 0) then
            call h5fclose_f(fid, ierr2)
            return
         end if
         call h5dget_space_f(did, fsp, ierr)
         if (ierr == 0) then
            call h5sget_simple_extent_dims_f(fsp, dims, maxdims, rank)
            call h5sclose_f(fsp, ierr2)
            if (rank /= 2) then
               ierr = -1
            else if (dims(1) /= int(n, HSIZE_T)) then
               ierr = -1
            end if
         end if
         if (ierr == 0) then
            start = [0_HSIZE_T, dims(2)]
            cnt = [int(n, HSIZE_T), 1_HSIZE_T]
            dims(2) = dims(2) + 1
            call h5dset_extent_f(did, dims, ierr)
            if (ierr == 0) call h5dget_space_f(did, fsp, ierr)
            if (ierr == 0) then
               call h5sselect_hyperslab_f(fsp, H5S_SELECT_SET_F, start, cnt, ierr)
               if (ierr == 0) call h5screate_simple_f(2, cnt, msp, ierr)
               if (ierr == 0) then
                  call h5dwrite_f(did, H5T_NATIVE_DOUBLE, row, cnt, ierr, &
                     mem_space_id=msp, file_space_id=fsp)
                  call h5sclose_f(msp, ierr2)
               end if
               call h5sclose_f(fsp, ierr2)
            end if
         end if
         call h5dclose_f(did, ierr2)
         call h5fclose_f(fid, ierr2)
         if (ierr == 0) ierr = ierr2
      end subroutine append_row


      subroutine move_aside(fname, model_number)
         character (len=*), intent(in) :: fname
         integer, intent(in) :: model_number
         character (len=strlen) :: bad_name
         logical :: exists
         inquire(file=trim(fname), exist=exists)
         if (.not. exists) return
         write(bad_name,'(a,a,i0)') trim(fname), '.unreadable_at_model_', model_number
         write(*,'(a)') 'hdf5_logs: cannot append to ' // trim(fname) // &
            ', moved it to ' // trim(bad_name) // ' and starting a new file'
         call execute_command_line('mv -f "' // trim(fname) // '" "' // trim(bad_name) // '"')
      end subroutine move_aside


      ! ------------------------------------------------------------------ profiles

      ! do_save_profiles (star/private/profile.f90), writing HDF5
      subroutine save_profile_h5(s, priority, ierr_opt)
         type (star_info), pointer :: s
         integer, intent(in) :: priority
         integer, intent(out), optional :: ierr_opt
         integer, allocatable :: model_numbers(:), model_priorities(:), model_logs(:)
         integer :: nz, max_num_mods, num_models, profile_number, ierr
         character (len=strlen) :: index_name, fname

         ierr = 0
         nz = s% nz
         if (.not. s% v_flag) s% v(1:nz) = 0
         if (.not. s% u_flag) s% u(1:nz) = 0
         if (.not. s% rotation_flag) s% omega(1:nz) = 0

         max_num_mods = s% max_num_profile_models
         if (max_num_mods < 0) max_num_mods = s% model_number
         allocate(model_numbers(max_num_mods), model_priorities(max_num_mods), &
            model_logs(max_num_mods))

         call ensure_log_dir(s)
         index_name = trim(s% log_directory) // '/' // trim(s% profiles_index_name)
         call read_profiles_info(index_name, max_num_mods, num_models, &
            model_numbers, model_priorities, model_logs)
         call make_room_for_profile_info(s% model_number, max_num_mods, num_models, &
            model_numbers, model_priorities, model_logs)
         call pick_model_profile_number(max_num_mods, num_models, model_logs, &
            profile_number, ierr)
         if (ierr == 0) then
            write(fname,'(a,i0,a)') trim(s% log_directory) // '/' // &
               trim(s% profile_data_prefix), profile_number, '.h5'
            num_models = num_models + 1
            model_numbers(num_models) = s% model_number
            model_priorities(num_models) = priority
            model_logs(num_models) = profile_number
            ! file first, then the index (as MESA does)
            call write_profile_file(s, fname, ierr)
            ! with ASCII on, MESA itself writes profiles.index right after this
            if (log_mode == mode_hdf5) then
               s% save_profiles_model_priority = delta_priority
               if (ierr == 0) call write_profiles_list(index_name, num_models, &
                  model_numbers, model_priorities, model_logs, ierr)
            end if
         end if
         if (ierr /= 0) write(*,'(a,i0)') 'hdf5_logs: failed to save profile for model ', &
            s% model_number
         if (present(ierr_opt)) ierr_opt = ierr
      end subroutine save_profile_h5


      ! write_profile_info (star/private/profile.f90), writing HDF5
      subroutine write_profile_file(s, fname, ierr)
         type (star_info), pointer :: s
         character (len=*), intent(in) :: fname
         integer, intent(out) :: ierr
         character (len=maxlen_profile_column_name), pointer :: names(:)
         real(dp), pointer :: vals(:,:)
         logical, pointer :: is_int(:)
         logical, allocatable :: raw(:)
         real(dp), allocatable :: out(:,:)
         integer, allocatable :: int_flags(:)
         integer :: nz, numcols, num_extra, ncols, nrows, j, jj, k, kk, col, spec, ierr2
         integer(HID_T) :: fid, sid, did
         integer(HSIZE_T) :: dims(2)
         real(dp) :: v

         ierr = 0
         nz = s% nz
         numcols = num_standard_profile_columns(s)
         num_extra = s% how_many_extra_profile_columns(s% id)
         ncols = numcols + num_extra
         if (ncols <= 0) return
         allocate(names(ncols), vals(nz, ncols), is_int(ncols))
         call get_data_for_profile_columns(s, nz, names, vals, is_int, ierr)
         if (ierr /= 0) then
            deallocate(names, vals, is_int)
            return
         end if

         ! profile.f90 writes 1d99 for bad values in the regular columns, abundance
         ! and extra columns are written as they are
         allocate(raw(ncols))
         raw = .false.
         col = 0
         do j = 1, size(s% profile_column_spec)
            spec = s% profile_column_spec(j)
            if (spec == add_abundances .or. spec == add_log_abundances) then
               do jj = 1, s% species
                  col = col + 1
                  if (col <= numcols) raw(col) = .true.
               end do
            else if (spec == raw_rate_offset .or. spec == screened_rate_offset .or. &
                     spec == eps_nuc_rate_offset .or. spec == eps_neu_rate_offset) then
               col = col + s% num_reactions
            else
               col = col + 1
            end if
         end do
         raw(numcols+1:ncols) = .true.

         ! max_num_profile_zones subsampling, as in profile.f90
         if (s% max_num_profile_zones > 1) then
            nrows = min(nz, s% max_num_profile_zones)
         else
            nrows = nz
         end if
         allocate(out(ncols, nrows))
         do k = 1, nrows
            if (nrows > 1 .and. nrows < nz) then
               kk = floor(1.5d0 + dble(nz-1)*dble(k-1)/dble(nrows-1))
            else
               kk = k
            end if
            do j = 1, ncols
               v = vals(kk, j)
               if (.not. (is_int(j) .or. raw(j))) then
                  if (is_bad_num(v)) v = 1d99
               end if
               out(j, k) = v
            end do
         end do

         allocate(int_flags(ncols))
         do j = 1, ncols
            int_flags(j) = merge(1, 0, is_int(j))
         end do

         call ensure_log_dir(s)
         call create_file(fname, fid, ierr)
         if (ierr == 0) then
            call write_profile_header(s, fid, ierr)
            if (ierr == 0) call write_columns_info(fid, names, int_flags, ncols, ierr)
            if (ierr == 0) then
               dims = [int(ncols, HSIZE_T), int(nrows, HSIZE_T)]
               call h5screate_simple_f(2, dims, sid, ierr)
               if (ierr == 0) then
                  call h5dcreate_f(fid, 'data', H5T_IEEE_F64LE, sid, did, ierr)
                  if (ierr == 0) then
                     call h5dwrite_f(did, H5T_NATIVE_DOUBLE, out, dims, ierr)
                     call h5dclose_f(did, ierr2)
                  end if
                  call h5sclose_f(sid, ierr2)
               end if
            end if
            call h5fclose_f(fid, ierr2)
            if (ierr == 0) ierr = ierr2
         end if
         if (ierr == 0) num_profiles_written = num_profiles_written + 1

         deallocate(names, vals, is_int)
      end subroutine write_profile_file


      ! header items, as in profile.f90 do_profile_info
      subroutine write_profile_header(s, fid, ierr)
         type (star_info), pointer :: s
         integer(HID_T), intent(in) :: fid
         integer, intent(out) :: ierr
         integer :: num_extra, j
         character (len=maxlen_profile_column_name), allocatable :: extra_names(:)
         real(dp), allocatable :: extra_vals(:)

         ierr = 0
         call attr_int(fid, 'model_number', s% model_number, ierr)
         call attr_int(fid, 'num_zones', s% nz, ierr)
         call val('initial_mass', s% initial_mass)
         call val('initial_z', s% initial_z)
         call val('star_age', s% star_age)
         call val('time_step', s% time_step)
         if (s% M_center /= 0d0) call val('M_center', s% M_center)
         if (s% v_center /= 0d0) call val('v_center', s% v_center)
         if (s% R_center /= 0d0) call val('R_center', s% R_center)
         if (s% L_center /= 0d0) call val('L_center', s% L_center)
         call val('Teff', s% Teff)
         call val('photosphere_L', s% photosphere_L)
         call val('photosphere_r', s% photosphere_r)
         call val('center_eta', s% center_degeneracy)
         call val('center_h1', s% center_h1)
         call val('center_he3', s% center_he3)
         call val('center_he4', s% center_he4)
         call val('center_c12', s% center_c12)
         call val('center_n14', s% center_n14)
         call val('center_o16', s% center_o16)
         call val('center_ne20', s% center_ne20)
         call val('star_mass', s% star_mass)
         call val('star_mdot', s% star_mdot)
         call val('star_mass_h1', s% star_mass_h1)
         call val('star_mass_he3', s% star_mass_he3)
         call val('star_mass_he4', s% star_mass_he4)
         call val('star_mass_c12', s% star_mass_c12)
         call val('star_mass_n14', s% star_mass_n14)
         call val('star_mass_o16', s% star_mass_o16)
         call val('star_mass_ne20', s% star_mass_ne20)
         call val('he_core_mass', s% he_core_mass)
         call val('co_core_mass', s% co_core_mass)
         call val('fe_core_mass', s% fe_core_mass)
         call val('neutron_rich_core_mass', s% neutron_rich_core_mass)
         call val('dynamic_time', s% dynamic_timescale)
         call val('kh_timescale', s% kh_timescale)
         call val('nuc_timescale', s% nuc_timescale)
         call val('power_nuc_burn', s% power_nuc_burn)
         call val('power_h_burn', s% power_h_burn)
         call val('power_he_burn', s% power_he_burn)
         call val('power_neu', s% power_neutrinos)
         call val('burn_min1', s% burn_min1)
         call val('burn_min2', s% burn_min2)
         call val('time_seconds', s% time)
         call attr_str(fid, 'version_number', version_number, ierr)
         if (s% profile_header_include_sys_details) then
            call attr_str(fid, 'compiler', compiler_name, ierr)
            call attr_str(fid, 'build', compiler_version_name, ierr)
            call attr_str(fid, 'MESA_SDK_version', mesasdk_version_name, ierr)
            call attr_str(fid, 'math_backend', math_backend, ierr)
            call attr_str(fid, 'date', date, ierr)
         end if
         call val('msun', msun)
         call val('rsun', rsun)
         call val('lsun', lsun)
         num_extra = s% how_many_extra_profile_header_items(s% id)
         if (num_extra > 0) then
            allocate(extra_names(num_extra), extra_vals(num_extra))
            extra_names = 'unknown'
            extra_vals = -1d99
            call s% data_for_extra_profile_header_items( &
               s% id, num_extra, extra_names, extra_vals, ierr)
            if (ierr /= 0) return
            do j = 1, num_extra
               call val(extra_names(j), extra_vals(j))
            end do
         end if

         contains

         subroutine val(name, x)
            character (len=*), intent(in) :: name
            real(dp), intent(in) :: x
            real(dp) :: v
            integer :: ierr1
            v = x
            if (is_bad_num(v)) v = 0  ! profile.f90 do_val
            ierr1 = 0
            call attr_dbl(fid, name, v, ierr1)
            if (ierr == 0) ierr = ierr1
         end subroutine val

      end subroutine write_profile_header


      ! ------------------------------------------------- profiles.index (as profile.f90)

      subroutine read_profiles_info(fname, max_num_mods, num_models, &
            model_numbers, model_priorities, model_logs)
         character (len=*), intent(in) :: fname
         integer, intent(in) :: max_num_mods
         integer, intent(out) :: num_models
         integer, intent(inout) :: model_numbers(:), model_priorities(:), model_logs(:)
         integer :: iounit, i, ierr
         num_models = 0
         open(newunit=iounit, file=trim(fname), action='read', status='old', iostat=ierr)
         if (ierr == 0) then
            read(iounit, *, iostat=ierr) num_models
            if (ierr == 0) then
               if (num_models > max_num_mods) num_models = max_num_mods
               do i = 1, num_models
                  read(iounit, *, iostat=ierr) model_numbers(i), model_priorities(i), model_logs(i)
                  if (ierr /= 0) exit
               end do
            end if
            close(iounit)
            if (ierr /= 0) num_models = 0
         end if
      end subroutine read_profiles_info


      subroutine make_room_for_profile_info(model_number, max_num_mods, num_models, &
            model_numbers, model_priorities, model_logs)
         integer, intent(in) :: model_number, max_num_mods
         integer, intent(inout) :: num_models
         integer, intent(inout) :: model_numbers(:), model_priorities(:), model_logs(:)
         integer :: i, j, nm
         ! delete models with model number greater or equal to current model number
         nm = num_models
         j = 0
         do i = 1, nm
            if (model_numbers(i) < model_number .and. model_logs(i) <= max_num_mods) then
               j = j + 1
               if (j < i) then
                  model_numbers(j) = model_numbers(i)
                  model_priorities(j) = model_priorities(i)
                  model_logs(j) = model_logs(i)
               end if
            end if
         end do
         num_models = j
         if (num_models == max_num_mods) then  ! delete the lowest priority, oldest one
            j = 1
            do i = 2, num_models
               if (model_priorities(i) < model_priorities(j)) then
                  j = i
               else if (model_priorities(i) == model_priorities(j) .and. &
                        model_numbers(i) < model_numbers(j)) then
                  j = i
               end if
            end do
            do i = j+1, num_models
               model_numbers(i-1) = model_numbers(i)
               model_priorities(i-1) = model_priorities(i)
               model_logs(i-1) = model_logs(i)
            end do
            num_models = num_models - 1
         end if
      end subroutine make_room_for_profile_info


      subroutine pick_model_profile_number(max_num_mods, num_models, model_logs, &
            profile_number, ierr)
         integer, intent(in) :: max_num_mods, num_models
         integer, intent(in) :: model_logs(:)
         integer, intent(out) :: profile_number, ierr
         logical :: in_use(max_num_mods)
         integer :: i
         ierr = 0
         in_use = .false.
         do i = 1, num_models
            in_use(model_logs(i)) = .true.
         end do
         profile_number = 0
         do i = 1, max_num_mods
            if (.not. in_use(i)) then
               profile_number = i
               exit
            end if
         end do
         if (profile_number == 0) ierr = -1
      end subroutine pick_model_profile_number


      subroutine write_profiles_list(fname, num_models, &
            model_numbers, model_priorities, model_logs, ierr)
         character (len=*), intent(in) :: fname
         integer, intent(in) :: num_models
         integer, intent(in) :: model_numbers(:), model_priorities(:), model_logs(:)
         integer, intent(out) :: ierr
         integer :: iounit, i
         open(newunit=iounit, file=trim(fname), action='write', iostat=ierr)
         if (ierr /= 0) return
         if (num_models == 1) then
            write(iounit, *) num_models, &
               'model.    lines hold model number, priority, and profile number.'
         else
            write(iounit, *) num_models, &
               'models.    lines hold model number, priority, and profile number.'
         end if
         do i = 1, num_models
            write(iounit, *) model_numbers(i), model_priorities(i), model_logs(i)
         end do
         close(iounit)
      end subroutine write_profiles_list


      ! ------------------------------------------------------------------ HDF5 helpers

      ! new file (truncating), root attributes kept in creation order
      subroutine create_file(fname, fid, ierr)
         character (len=*), intent(in) :: fname
         integer(HID_T), intent(out) :: fid
         integer, intent(out) :: ierr
         integer(HID_T) :: fcpl
         integer :: ierr2
         call h5pcreate_f(H5P_FILE_CREATE_F, fcpl, ierr)
         if (ierr /= 0) return
         call h5pset_attr_creation_order_f(fcpl, &
            ior(H5P_CRT_ORDER_TRACKED_F, H5P_CRT_ORDER_INDEXED_F), ierr)
         if (ierr == 0) call h5fcreate_f(trim(fname), H5F_ACC_TRUNC_F, fid, ierr, &
            creation_prp=fcpl)
         call h5pclose_f(fcpl, ierr2)
         if (ierr /= 0) write(*,'(a)') 'hdf5_logs: failed to create ' // trim(fname)
      end subroutine create_file


      subroutine write_columns_info(fid, names, int_flags, n, ierr)
         integer(HID_T), intent(in) :: fid
         character (len=*), intent(in) :: names(:)
         integer, intent(in) :: int_flags(:)
         integer, intent(in) :: n
         integer, intent(out) :: ierr
         integer(HID_T) :: sid, did, tid
         integer(HSIZE_T) :: dims(1)
         character (len=:), allocatable :: buf(:)
         integer :: L, j, ierr2

         L = 1
         do j = 1, n
            L = max(L, len_trim(names(j)))
         end do
         allocate(character(len=L) :: buf(n))
         do j = 1, n
            buf(j) = repeat(char(0), L)
            buf(j)(1:len_trim(names(j))) = trim(names(j))
         end do
         dims(1) = n

         call h5screate_simple_f(1, dims, sid, ierr)
         if (ierr /= 0) return
         call h5tcopy_f(H5T_FORTRAN_S1, tid, ierr)
         if (ierr == 0) call h5tset_size_f(tid, int(L, SIZE_T), ierr)
         if (ierr == 0) call h5tset_strpad_f(tid, H5T_STR_NULLPAD_F, ierr)
         if (ierr == 0) call h5dcreate_f(fid, 'column_names', tid, sid, did, ierr)
         if (ierr == 0) then
            call h5dwrite_f(did, tid, buf, dims, ierr)
            call h5dclose_f(did, ierr2)
         end if
         call h5tclose_f(tid, ierr2)
         if (ierr == 0) call h5dcreate_f(fid, 'column_is_int', H5T_STD_I32LE, sid, did, ierr)
         if (ierr == 0) then
            call h5dwrite_f(did, H5T_NATIVE_INTEGER, int_flags(1:n), dims, ierr)
            call h5dclose_f(did, ierr2)
         end if
         call h5sclose_f(sid, ierr2)
      end subroutine write_columns_info


      subroutine attr_dbl(loc, name, x, ierr)
         integer(HID_T), intent(in) :: loc
         character (len=*), intent(in) :: name
         real(dp), intent(in) :: x
         integer, intent(inout) :: ierr
         integer(HID_T) :: sid, aid
         integer(HSIZE_T), parameter :: dims(1) = [1_HSIZE_T]
         logical :: exists
         integer :: ierr1, ierr2
         call h5aexists_f(loc, trim(name), exists, ierr1)
         if (ierr1 == 0 .and. .not. exists) then  ! duplicate names: keep the first
            call h5screate_f(H5S_SCALAR_F, sid, ierr1)
            if (ierr1 == 0) then
               call h5acreate_f(loc, trim(name), H5T_IEEE_F64LE, sid, aid, ierr1)
               if (ierr1 == 0) then
                  call h5awrite_f(aid, H5T_NATIVE_DOUBLE, x, dims, ierr1)
                  call h5aclose_f(aid, ierr2)
               end if
               call h5sclose_f(sid, ierr2)
            end if
         end if
         if (ierr == 0) ierr = ierr1
      end subroutine attr_dbl


      subroutine attr_int(loc, name, i, ierr)
         integer(HID_T), intent(in) :: loc
         character (len=*), intent(in) :: name
         integer, intent(in) :: i
         integer, intent(inout) :: ierr
         integer(HID_T) :: sid, aid
         integer(HSIZE_T), parameter :: dims(1) = [1_HSIZE_T]
         logical :: exists
         integer :: ierr1, ierr2
         call h5aexists_f(loc, trim(name), exists, ierr1)
         if (ierr1 == 0 .and. .not. exists) then
            call h5screate_f(H5S_SCALAR_F, sid, ierr1)
            if (ierr1 == 0) then
               call h5acreate_f(loc, trim(name), H5T_STD_I32LE, sid, aid, ierr1)
               if (ierr1 == 0) then
                  call h5awrite_f(aid, H5T_NATIVE_INTEGER, i, dims, ierr1)
                  call h5aclose_f(aid, ierr2)
               end if
               call h5sclose_f(sid, ierr2)
            end if
         end if
         if (ierr == 0) ierr = ierr1
      end subroutine attr_int


      subroutine attr_str(loc, name, str, ierr)
         integer(HID_T), intent(in) :: loc
         character (len=*), intent(in) :: name, str
         integer, intent(inout) :: ierr
         integer(HID_T) :: sid, aid, tid
         integer(HSIZE_T), parameter :: dims(1) = [1_HSIZE_T]
         logical :: exists
         integer :: ierr1, ierr2, L
         character (len=:), allocatable :: buf
         L = max(1, len_trim(str))
         allocate(character(len=L) :: buf)
         buf = repeat(char(0), L)
         buf(1:len_trim(str)) = trim(str)
         call h5aexists_f(loc, trim(name), exists, ierr1)
         if (ierr1 == 0 .and. .not. exists) then
            call h5screate_f(H5S_SCALAR_F, sid, ierr1)
            if (ierr1 == 0) then
               call h5tcopy_f(H5T_FORTRAN_S1, tid, ierr1)
               if (ierr1 == 0) call h5tset_size_f(tid, int(L, SIZE_T), ierr1)
               if (ierr1 == 0) call h5tset_strpad_f(tid, H5T_STR_NULLPAD_F, ierr1)
               if (ierr1 == 0) call h5acreate_f(loc, trim(name), tid, sid, aid, ierr1)
               if (ierr1 == 0) then
                  call h5awrite_f(aid, tid, buf, dims, ierr1)
                  call h5aclose_f(aid, ierr2)
               end if
               call h5tclose_f(tid, ierr2)
               call h5sclose_f(sid, ierr2)
            end if
         end if
         if (ierr == 0) ierr = ierr1
      end subroutine attr_str


      ! ------------------------------------------------------------------ misc

      ! 'history.data' -> 'history.h5', 'profile_final.data' -> 'profile_final.h5'
      function h5_name(name) result(out)
         character (len=*), intent(in) :: name
         character (len=len_trim(name)+3) :: out
         integer :: n
         n = len_trim(name)
         if (n > 5) then
            if (name(n-4:n) == '.data') then
               out = name(1:n-5) // '.h5'
               return
            end if
         end if
         out = name(1:n) // '.h5'
      end function h5_name


      subroutine ensure_log_dir(s)
         type (star_info), pointer :: s
         if (.not. folder_exists(trim(s% log_directory))) call mkdir(trim(s% log_directory))
      end subroutine ensure_log_dir


      subroutine add_clock(t0)
         integer(8), intent(in) :: t0
         integer(8) :: t1
         call system_clock(t1)
         clock_used = clock_used + (t1 - t0)
      end subroutine add_clock

      end module hdf5_logs
