! compare_logs: check that HDF5 logs (src/hdf5_logs.f90) hold exactly the same
! data as MESA's ASCII logs.
!
!   compare_logs <ascii LOGS dir> <hdf5 LOGS dir> [<ascii final profile> <hdf5 final profile>]
!
! Compares history.data/history.h5, profiles.index, every profile<N>.data listed
! in the ASCII profiles.index against profile<N>.h5, and optionally the
! write_profile_when_terminate profile.  For each pair it checks the header
! items (names, order, values), the column names, the integer columns, the
! number of rows and every value (exact equality, the ASCII has 17 significant
! digits so a double reads back exactly).  Exit status 0 when everything matches.
!
! Build: see tools/build_compare_logs

      program compare_logs

      use hdf5
      use iso_fortran_env, only: int64, real64

      implicit none

      integer, parameter :: dp = real64
      character (len=4096) :: ascii_dir, h5_dir, ascii_final, h5_final
      integer :: nargs, ierr, total_bad, nfiles
      integer :: num_models, i, iu, ios
      integer, allocatable :: model_numbers(:), priorities(:), profile_numbers(:)
      character (len=4096) :: a_name, h_name
      logical :: exists

      nargs = command_argument_count()
      if (nargs /= 2 .and. nargs /= 4) then
         write(*,'(a)') 'usage: compare_logs <ascii LOGS dir> <hdf5 LOGS dir> ' // &
            '[<ascii final profile> <hdf5 final profile>]'
         stop 2
      end if
      call get_command_argument(1, ascii_dir)
      call get_command_argument(2, h5_dir)

      call h5open_f(ierr)
      total_bad = 0
      nfiles = 0

      call compare_pair(trim(ascii_dir)//'/history.data', trim(h5_dir)//'/history.h5')

      ! profiles.index must be identical
      call compare_text(trim(ascii_dir)//'/profiles.index', trim(h5_dir)//'/profiles.index')

      inquire(file=trim(ascii_dir)//'/profiles.index', exist=exists)
      if (exists) then
         open(newunit=iu, file=trim(ascii_dir)//'/profiles.index', status='old', action='read')
         read(iu, *) num_models
         allocate(model_numbers(num_models), priorities(num_models), profile_numbers(num_models))
         do i = 1, num_models
            read(iu, *, iostat=ios) model_numbers(i), priorities(i), profile_numbers(i)
         end do
         close(iu)
         do i = 1, num_models
            write(a_name,'(a,i0,a)') trim(ascii_dir)//'/profile', profile_numbers(i), '.data'
            write(h_name,'(a,i0,a)') trim(h5_dir)//'/profile', profile_numbers(i), '.h5'
            call compare_pair(a_name, h_name)
         end do
      end if

      if (nargs == 4) then
         call get_command_argument(3, ascii_final)
         call get_command_argument(4, h5_final)
         call compare_pair(ascii_final, h5_final)
      end if

      write(*,'(a)') '----------------------------------------------------------------'
      if (total_bad == 0) then
         write(*,'(a,i0,a)') 'ALL MATCH: ', nfiles, ' files compared, HDF5 == ASCII exactly'
      else
         write(*,'(a,i0,a,i0,a)') 'MISMATCH: ', total_bad, ' problems in ', nfiles, ' files'
         stop 1
      end if

      contains


      subroutine compare_pair(ascii_file, h5_file)
         character (len=*), intent(in) :: ascii_file, h5_file
         character (len=:), allocatable :: lines(:)
         character (len=256), allocatable :: hnames(:), hvals(:), cnames(:), toks(:)
         character (len=256), allocatable :: h5_cnames(:), h5_attr_names(:)
         integer, allocatable :: h5_is_int(:)
         real(dp), allocatable :: h5_data(:,:)
         integer :: nlines, nh, nc, nrows, h5_nrows, h5_nc, r, c, nt, bad, shown, j, n_attr
         real(dp) :: a, b
         logical :: a_int, ok
         integer(HID_T) :: fid

         nfiles = nfiles + 1
         bad = 0
         call read_lines(ascii_file, lines, nlines, ok)
         if (.not. ok) then
            call problem('cannot read ' // ascii_file)
            return
         end if
         call h5fopen_f(trim(h5_file), H5F_ACC_RDONLY_F, fid, ierr)
         if (ierr /= 0) then
            call problem('cannot open ' // h5_file)
            return
         end if

         ! ---- header items: line 2 names, line 3 values
         call split(lines(2), hnames, nh)
         call split(lines(3), hvals, nt)
         call attr_names_in_order(fid, h5_attr_names, n_attr)
         if (n_attr /= nh) then
            call problem_n('header item count ascii/h5', nh, n_attr)
         end if
         do j = 1, min(nh, n_attr)
            if (trim(hnames(j)) /= trim(h5_attr_names(j))) then
               call problem('header item order: ascii ' // trim(hnames(j)) // &
                  ' h5 ' // trim(h5_attr_names(j)))
            end if
         end do
         do j = 1, nh
            call compare_attr(fid, hnames(j), hvals(j))
         end do

         ! ---- columns: line 6 names, data from line 7
         call split(lines(6), cnames, nc)
         nrows = nlines - 6
         do while (nrows > 0)
            if (len_trim(lines(6+nrows)) > 0) exit
            nrows = nrows - 1
         end do
         call read_h5_columns(fid, h5_cnames, h5_is_int, h5_data, h5_nc, h5_nrows)
         call h5fclose_f(fid, ierr)
         if (h5_nc /= nc) then
            call problem_n('column count ascii/h5', nc, h5_nc)
            return
         end if
         do c = 1, nc
            if (trim(cnames(c)) /= trim(h5_cnames(c))) &
               call problem('column name: ascii ' // trim(cnames(c)) // ' h5 ' // trim(h5_cnames(c)))
         end do
         if (h5_nrows /= nrows) then
            call problem_n('row count ascii/h5', nrows, h5_nrows)
            return
         end if

         shown = 0
         do r = 1, nrows
            call split(lines(6+r), toks, nt)
            if (nt /= nc) then
               call problem_n('tokens in ascii row', nt, nc)
               cycle
            end if
            do c = 1, nc
               call parse_number(toks(c), a, a_int)
               b = h5_data(c, r)
               if (a_int .neqv. (h5_is_int(c) == 1)) then
                  bad = bad + 1
                  if (shown < 5) then
                     write(*,'(2a)') '   integer flag differs for column ', trim(cnames(c))
                     shown = shown + 1
                  end if
               end if
               if (.not. same(a, b)) then
                  bad = bad + 1
                  if (shown < 5) then
                     write(*,'(a,i0,3a,es26.17,a,es26.17)') '   row ', r, ' column ', &
                        trim(cnames(c)), ': ascii ', a, ' h5 ', b
                     shown = shown + 1
                  end if
               end if
            end do
         end do
         if (bad > 0) then
            write(*,'(a,i0,2a)') 'DIFF  ', bad, ' values differ in ', trim(ascii_file)
            total_bad = total_bad + bad
         else
            write(*,'(a,i0,a,i0,3a)') 'ok    ', nrows, ' rows x ', nc, ' columns  ', &
               trim(basename(ascii_file)), ' == ' // trim(basename(h5_file))
         end if
      end subroutine compare_pair


      logical function same(a, b)
         real(dp), intent(in) :: a, b
         same = (a == b) .or. (a /= a .and. b /= b)
      end function same


      subroutine compare_attr(fid, name, ascii_val)
         integer(HID_T), intent(in) :: fid
         character (len=*), intent(in) :: name, ascii_val
         integer(HID_T) :: aid, tid
         integer :: cls, ival
         integer(SIZE_T) :: sz
         integer(HSIZE_T) :: dims(1) = [1_HSIZE_T]
         real(dp) :: dval, a
         character (len=:), allocatable :: sval
         character (len=256) :: want
         logical :: exists, a_int
         call h5aexists_f(fid, trim(name), exists, ierr)
         if (.not. exists) then
            call problem('header item missing in h5: ' // trim(name))
            return
         end if
         call h5aopen_f(fid, trim(name), aid, ierr)
         call h5aget_type_f(aid, tid, ierr)
         call h5tget_class_f(tid, cls, ierr)
         if (cls == H5T_STRING_F) then
            call h5tget_size_f(tid, sz, ierr)
            allocate(character(len=sz) :: sval)
            call h5aread_f(aid, tid, sval, dims, ierr)
            want = ascii_val
            if (want(1:1) == '"') want = want(2:len_trim(want)-1)
            if (trim(strip_nul(sval)) /= trim(want)) &
               call problem('header ' // trim(name) // ': ascii ' // trim(want) // &
                  ' h5 ' // trim(strip_nul(sval)))
         else if (cls == H5T_INTEGER_F) then
            call h5aread_f(aid, H5T_NATIVE_INTEGER, ival, dims, ierr)
            call parse_number(ascii_val, a, a_int)
            if (.not. a_int .or. a /= dble(ival)) &
               call problem('header ' // trim(name) // ': ascii ' // trim(ascii_val))
         else
            call h5aread_f(aid, H5T_NATIVE_DOUBLE, dval, dims, ierr)
            call parse_number(ascii_val, a, a_int)
            if (.not. same(a, dval)) &
               call problem('header ' // trim(name) // ': ascii ' // trim(ascii_val))
         end if
         call h5tclose_f(tid, ierr)
         call h5aclose_f(aid, ierr)
      end subroutine compare_attr


      subroutine attr_names_in_order(fid, names, n)
         integer(HID_T), intent(in) :: fid
         character (len=256), allocatable, intent(out) :: names(:)
         integer, intent(out) :: n
         integer(HID_T) :: aid
         integer(HSIZE_T) :: idx
         integer(SIZE_T) :: nlen
         type(h5o_info_t) :: info
         integer :: j
         call h5oget_info_f(fid, info, ierr)
         n = int(info% num_attrs)
         allocate(names(n))
         do j = 1, n
            idx = j - 1
            call h5aopen_by_idx_f(fid, '.', H5_INDEX_CRT_ORDER_F, H5_ITER_INC_F, idx, aid, ierr)
            nlen = len(names(j))
            call h5aget_name_f(aid, nlen, names(j), ierr)
            call h5aclose_f(aid, ierr)
         end do
      end subroutine attr_names_in_order


      subroutine read_h5_columns(fid, names, is_int, data, nc, nrows)
         integer(HID_T), intent(in) :: fid
         character (len=256), allocatable, intent(out) :: names(:)
         integer, allocatable, intent(out) :: is_int(:)
         real(dp), allocatable, intent(out) :: data(:,:)
         integer, intent(out) :: nc, nrows
         integer(HID_T) :: did, tid, sid
         integer(HSIZE_T) :: dims(2), maxdims(2), d1(1), m1(1)
         integer(SIZE_T) :: sz
         character (len=:), allocatable :: buf(:)
         integer :: rank, j

         call h5dopen_f(fid, 'column_names', did, ierr)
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
         allocate(names(nc))
         do j = 1, nc
            names(j) = strip_nul(buf(j))
         end do

         allocate(is_int(nc))
         call h5dopen_f(fid, 'column_is_int', did, ierr)
         call h5dread_f(did, H5T_NATIVE_INTEGER, is_int, d1, ierr)
         call h5dclose_f(did, ierr)

         call h5dopen_f(fid, 'data', did, ierr)
         call h5dget_space_f(did, sid, ierr)
         call h5sget_simple_extent_dims_f(sid, dims, maxdims, rank)
         call h5sclose_f(sid, ierr)
         nrows = int(dims(2))
         allocate(data(dims(1), dims(2)))
         if (nrows > 0) call h5dread_f(did, H5T_NATIVE_DOUBLE, data, dims, ierr)
         call h5dclose_f(did, ierr)
      end subroutine read_h5_columns


      subroutine compare_text(fa, fb)
         character (len=*), intent(in) :: fa, fb
         character (len=:), allocatable :: la(:), lb(:)
         integer :: na, nb, j
         logical :: oka, okb
         call read_lines(fa, la, na, oka)
         call read_lines(fb, lb, nb, okb)
         if (.not. (oka .or. okb)) return  ! neither has an index
         nfiles = nfiles + 1
         if (.not. (oka .and. okb)) then
            call problem('profiles.index missing in one of the dirs')
            return
         end if
         if (na /= nb) then
            call problem_n('profiles.index lines ascii/h5', na, nb)
            return
         end if
         do j = 1, na
            if (trim(la(j)) /= trim(lb(j))) then
               call problem('profiles.index differs: ' // trim(la(j)) // ' | ' // trim(lb(j)))
               return
            end if
         end do
         write(*,'(a,i0,a)') 'ok    profiles.index identical (', na - 1, ' profiles)'
      end subroutine compare_text


      subroutine problem(msg)
         character (len=*), intent(in) :: msg
         write(*,'(2a)') 'DIFF  ', trim(msg)
         total_bad = total_bad + 1
      end subroutine problem


      subroutine problem_n(msg, i1, i2)
         character (len=*), intent(in) :: msg
         integer, intent(in) :: i1, i2
         write(*,'(3a,i0,a,i0)') 'DIFF  ', trim(msg), ': ', i1, ' / ', i2
         total_bad = total_bad + 1
      end subroutine problem_n


      ! integer tokens (no '.', exponent or letters) are MESA integer columns
      subroutine parse_number(tok, x, is_int)
         character (len=*), intent(in) :: tok
         real(dp), intent(out) :: x
         logical, intent(out) :: is_int
         integer(int64) :: i8
         integer :: ios
         is_int = (verify(trim(tok), '+-0123456789') == 0)
         if (is_int) then
            read(tok, *, iostat=ios) i8
            x = dble(i8)
         else
            read(tok, *, iostat=ios) x
         end if
         if (ios /= 0) then
            write(*,'(2a)') '   cannot parse number: ', trim(tok)
            x = huge(x)
         end if
      end subroutine parse_number


      ! whitespace separated tokens, "quoted strings" kept whole
      subroutine split(line, toks, n)
         character (len=*), intent(in) :: line
         character (len=256), allocatable, intent(out) :: toks(:)
         integer, intent(out) :: n
         integer :: i, L, start, cap
         character (len=256), allocatable :: tmp(:)
         cap = 64
         allocate(toks(cap))
         n = 0
         L = len_trim(line)
         i = 1
         do while (i <= L)
            if (line(i:i) == ' ') then
               i = i + 1
               cycle
            end if
            start = i
            if (line(i:i) == '"') then
               i = i + 1
               do while (i <= L)
                  if (line(i:i) == '"') exit
                  i = i + 1
               end do
               i = i + 1
            else
               do while (i <= L)
                  if (line(i:i) == ' ') exit
                  i = i + 1
               end do
            end if
            n = n + 1
            if (n > cap) then
               allocate(tmp(2*cap))
               tmp(1:cap) = toks
               call move_alloc(tmp, toks)
               cap = 2*cap
            end if
            toks(n) = line(start:min(i-1, L))
         end do
      end subroutine split


      subroutine read_lines(fname, lines, n, ok)
         character (len=*), intent(in) :: fname
         character (len=:), allocatable, intent(out) :: lines(:)
         integer, intent(out) :: n
         logical, intent(out) :: ok
         character (len=:), allocatable :: line
         integer :: iu, ios, maxlen, j
         character (len=:), allocatable :: tmp(:)
         ok = .false.
         n = 0
         open(newunit=iu, file=trim(fname), status='old', action='read', iostat=ios)
         if (ios /= 0) return
         maxlen = 1
         do
            call get_line(iu, line, ios)
            if (ios /= 0) exit
            n = n + 1
            maxlen = max(maxlen, len(line))
         end do
         rewind(iu)
         allocate(character(len=maxlen) :: tmp(n))
         do j = 1, n
            call get_line(iu, line, ios)
            tmp(j) = line
         end do
         close(iu)
         call move_alloc(tmp, lines)
         ok = .true.
      end subroutine read_lines


      subroutine get_line(iu, line, ios)
         integer, intent(in) :: iu
         character (len=:), allocatable, intent(out) :: line
         integer, intent(out) :: ios
         character (len=8192) :: chunk
         integer :: sz
         line = ''
         do
            read(iu, '(a)', advance='no', iostat=ios, size=sz) chunk
            line = line // chunk(1:sz)
            if (ios /= 0) exit
         end do
         if (is_iostat_eor(ios)) ios = 0
      end subroutine get_line


      function strip_nul(str) result(out)
         character (len=*), intent(in) :: str
         character (len=len(str)) :: out
         integer :: k
         out = str
         k = index(out, char(0))
         if (k > 0) out(k:) = ' '
      end function strip_nul


      function basename(path) result(out)
         character (len=*), intent(in) :: path
         character (len=len(path)) :: out
         integer :: k
         k = index(path, '/', back=.true.)
         out = path(k+1:)
      end function basename

      end program compare_logs
