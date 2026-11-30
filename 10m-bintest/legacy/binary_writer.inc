! ============================================================================
! binary_writer.inc — binary history/profile writer extension (part 2)
! (lives inside the work directory's run_star_extras module; no MESA edits)
!
! Writes history/profile in the binary_logs format (magic "MESABIN1") with
! columns taken from history_columns.list / profile_columns.list, including
! MESA's list grammar:
!   * family prefixes: "center h1" -> center_h1, "total_mass h1 he4" -> ...
!   * region directives: "burning_regions N", "mixing_regions N" -> 2N cols
!   * categories: "add_reaction_categories", or explicit category names
! The extras hooks (data_for_extra_history/profile_columns) are honored too.
! ============================================================================

! ---------------------------------------------------------------------------
      real(dp) function bin_safe_log10(x)
         real(dp), intent(in) :: x
         if (x > 0d0) then
            bin_safe_log10 = log10(x)
         else
            bin_safe_log10 = -99d0
         end if
      end function bin_safe_log10

! ---------------------------------------------------------------------------
      subroutine bin_ensure_dir(dirpath)
         character(len=*), intent(in) :: dirpath
         character(len=1024) :: cmd
         integer :: rc
         cmd = 'mkdir -p ' // trim(dirpath)
         call execute_command_line(cmd, exitstat=rc)
      end subroutine bin_ensure_dir

! ---------------------------------------------------------------------------
! List grammar: line tokens; family prefix expands over following species.
! Directives consume extra numeric token and are not columns themselves.
! ---------------------------------------------------------------------------
      subroutine bin_read_column_list(fname, n, names, nburn, nmix)
         character(len=*), intent(in) :: fname
         integer, intent(out) :: n
         character(len=64), intent(out) :: names(:)
         integer, intent(out) :: nburn, nmix
         integer :: iu, ios, j, k, ntok
         character(len=4096) :: line
         character(len=64) :: toks(64), fam
         logical :: is_family, cat_all
         n = 0
         nburn = 0
         nmix = 0
         open(newunit=iu, file=trim(fname), status='old', action='read', iostat=ios)
         if (ios /= 0) return
         do
            read(iu, '(A)', iostat=ios) line
            if (ios /= 0) exit
            j = index(line, '!')
            if (j > 0) line = line(:j-1)
            line = adjustl(line)
            if (len_trim(line) == 0) cycle
            ! tokenize
            ntok = 0
            do
               if (len_trim(line) == 0) exit
               read(line, *) toks(ntok+1)
               ntok = ntok + 1
               j = index(line, trim(toks(ntok)))
               if (j <= 0) exit
               line = adjustl(line(j + len_trim(toks(ntok)):))
               if (ntok >= 64) exit
            end do
            if (ntok == 0) cycle
            ! directive handling
            select case (trim(toks(1)))
            case ('burning_regions')
               if (ntok >= 2) then
                  read(toks(2), *) nburn
               end if
               cycle
            case ('mixing_regions')
               if (ntok >= 2) then
                  read(toks(2), *) nmix
               end if
               cycle
            case ('burn_relr_regions', 'mix_relr_regions', &
                  'add_raw_rates', 'add_screened_rates', &
                  'add_eps_nuc_rates', 'add_eps_neu_rates')
               cycle
            case ('add_reaction_categories')
               call bin_add_all_categories(names, n)
               cycle
            end select
            ! family prefix?
            fam = ''
            select case (trim(toks(1)))
            case ('center', 'surface', 'average', 'log_center', &
                  'log_surface', 'log_average', 'total_mass', 'log_total_mass')
               fam = trim(toks(1))
            end select
            if (len_trim(fam) > 0) then
               do k = 2, ntok
                  if (n < size(names)) then
                     n = n + 1
                     write(names(n), '(A,A1,A)') trim(fam), '_', trim(toks(k))
                  end if
               end do
            else
               do k = 1, ntok
                  if (n < size(names)) then
                     n = n + 1
                     names(n) = trim(toks(k))
                  end if
               end do
            end if
         end do
         close(iu)
         ! append region columns (2 per region)
         do k = 1, nburn
            if (n < size(names)) then
               n = n + 1
               write(names(n), '(A,I0)') 'burn_type_', k
            end if
            if (n < size(names)) then
               n = n + 1
               write(names(n), '(A,I0)') 'burn_qtop_', k
            end if
         end do
         do k = 1, nmix
            if (n < size(names)) then
               n = n + 1
               write(names(n), '(A,I0)') 'mix_type_', k
            end if
            if (n < size(names)) then
               n = n + 1
               write(names(n), '(A,I0)') 'mix_qtop_', k
            end if
         end do
      end subroutine bin_read_column_list

! ---------------------------------------------------------------------------
      subroutine bin_write_header(u, kind, ncols, nmeta, mnames, mvals, names)
         integer, intent(in) :: u, kind, ncols, nmeta
         character(len=64), intent(in) :: mnames(:), mvals(:), names(:)
         character(len=8) :: magic
         integer :: i
         integer(kind=8) :: zero_rows
         magic = 'MESABIN1'
         zero_rows = 0
         write(u) magic
         write(u) 1        ! format version
         write(u) kind      ! 1 = history, 2 = profile
         write(u) zero_rows ! row count (patched at finalize)
         write(u) ncols
         write(u) nmeta
         do i = 1, nmeta
            write(u) len_trim(mnames(i))
            write(u) mnames(i)(:len_trim(mnames(i)))
            write(u) len_trim(mvals(i))
            write(u) mvals(i)(:len_trim(mvals(i)))
         end do
         do i = 1, ncols
            write(u) len_trim(names(i))
            write(u) names(i)(:len_trim(names(i)))
         end do
      end subroutine bin_write_header

! ---------------------------------------------------------------------------
      subroutine bin_finalize_rows(u, rows)
         integer, intent(in) :: u
         integer(kind=8), intent(in) :: rows
         write(u, pos=17) rows
      end subroutine bin_finalize_rows

! ---------------------------------------------------------------------------
      subroutine bin_history_open(s)
         type(star_info), pointer :: s
         integer :: ios, i
         character(len=256) :: fname
         integer :: nburn, nmix
         if (bin_h_initialized) return
         if (.not. allocated(bin_h_names)) allocate(bin_h_names(4000))
         call bin_read_column_list('history_columns.list', bin_h_ncols, bin_h_names, nburn, nmix)
         bin_h_nburn = nburn
         bin_h_nmix = nmix
         if (bin_h_ncols < 1) return
         bin_h_meta = 2
         allocate(bin_h_meta_names(bin_h_meta), bin_h_meta_vals(bin_h_meta))
         bin_h_meta_names(1) = 'mesa_version'
         bin_h_meta_vals(1) = 'r26.4.1'
         bin_h_meta_names(2) = 'dt_years'   ! extra header item from extras
         write(bin_h_meta_vals(2), '(ES25.16E3)') s% dt / bin_secyer
         fname = trim(s% log_directory) // '/history.bin'
         call bin_ensure_dir(trim(s% log_directory))
         open(newunit=bin_h_unit, file=trim(fname), status='replace', &
            access='stream', form='unformatted', iostat=ios)
         if (ios /= 0) return
         call bin_write_header(bin_h_unit, 1, bin_h_ncols, bin_h_meta, &
            bin_h_meta_names, bin_h_meta_vals, bin_h_names)
         bin_h_rows = 0
         bin_h_initialized = .true.
      end subroutine bin_history_open

! ---------------------------------------------------------------------------
      subroutine bin_history_append(s)
         type(star_info), pointer :: s
         integer :: ios
         real(dp), allocatable :: vals(:)
         if (.not. bin_h_initialized) call bin_history_open(s)
         if (.not. bin_h_initialized) return
         allocate(vals(bin_h_ncols))
         call bin_history_row(s, vals)
         write(bin_h_unit) vals
         bin_h_rows = bin_h_rows + 1
         deallocate(vals)
      end subroutine bin_history_append

! ---------------------------------------------------------------------------
      subroutine bin_history_close()
         if (bin_h_initialized .and. bin_h_unit /= -1) then
            call bin_finalize_rows(bin_h_unit, bin_h_rows)
            close(bin_h_unit)
            bin_h_unit = -1
         end if
      end subroutine bin_history_close

! ---------------------------------------------------------------------------
      subroutine bin_append_extra_profile_cols(names, n)
         character(len=64), intent(inout) :: names(:)
         integer, intent(inout) :: n
         integer :: j
         logical :: present
         present = .false.
         do j = 1, n
            if (trim(names(j)) == 'L_div_Ledd_effective') then
               present = .true.
               exit
            end if
         end do
         if (.not. present .and. n < size(names)) then
            n = n + 1
            names(n) = 'L_div_Ledd_effective'
         end if
      end subroutine bin_append_extra_profile_cols

      subroutine bin_profile_open(s, fname)
         type(star_info), pointer :: s
         character(len=*), intent(in) :: fname
         integer :: ios
         integer :: nburn, nmix
         if (bin_p_initialized) then
            call bin_profile_close()
         end if
         if (.not. allocated(bin_p_names)) allocate(bin_p_names(4000))
         call bin_read_column_list('profile_columns.list', bin_p_ncols, bin_p_names, nburn, nmix)
         ! append the extras hook's profile column (L_div_Ledd_effective)
         call bin_append_extra_profile_cols(bin_p_names, bin_p_ncols)
         if (bin_p_ncols < 1) return
         bin_p_meta = 3
         allocate(bin_p_meta_names(bin_p_meta), bin_p_meta_vals(bin_p_meta))
         bin_p_meta_names(1) = 'model_number'
         write(bin_p_meta_vals(1), '(I0)') s% model_number
         bin_p_meta_names(2) = 'star_age'
         write(bin_p_meta_vals(2), '(ES25.16E3)') s% star_age
         bin_p_meta_names(3) = 'num_zones'
         write(bin_p_meta_vals(3), '(I0)') s% nz
         open(newunit=bin_p_unit, file=trim(fname), status='replace', &
            access='stream', form='unformatted', iostat=ios)
         if (ios /= 0) return
         call bin_write_header(bin_p_unit, 2, bin_p_ncols, bin_p_meta, &
            bin_p_meta_names, bin_p_meta_vals, bin_p_names)
         bin_p_rows = 0
         bin_p_initialized = .true.
      end subroutine bin_profile_open

! ---------------------------------------------------------------------------
      subroutine bin_profile_append(s)
         type(star_info), pointer :: s
         integer :: ios, k
         character(len=256) :: fname
         real(dp), allocatable :: vals(:)
         if (.not. bin_p_initialized) then
            call bin_ensure_dir(trim(s% log_directory))
            write(fname, '(A,A,I0,A)') trim(s% log_directory), '/profile', &
               bin_next_profile_num, '.bin'
            call bin_profile_open(s, fname)
         end if
         if (.not. bin_p_initialized) return
         allocate(vals(bin_p_ncols))
         do k = 1, s% nz
            call bin_profile_row(s, k, vals)
            write(bin_p_unit) vals
            bin_p_rows = bin_p_rows + 1
         end do
         deallocate(vals)
      end subroutine bin_profile_append

! ---------------------------------------------------------------------------
      subroutine bin_profile_close()
         if (bin_p_initialized .and. bin_p_unit /= -1) then
            call bin_finalize_rows(bin_p_unit, bin_p_rows)
            close(bin_p_unit)
            bin_p_unit = -1
            bin_p_initialized = .false.
            bin_next_profile_num = bin_next_profile_num + 1
            if (allocated(bin_p_names)) deallocate(bin_p_names)
            if (allocated(bin_p_meta_names)) deallocate(bin_p_meta_names)
            if (allocated(bin_p_meta_vals)) deallocate(bin_p_meta_vals)
            bin_p_ncols = 0
         end if
      end subroutine bin_profile_close
