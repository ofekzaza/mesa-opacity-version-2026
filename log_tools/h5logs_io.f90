! Shared I/O for the log converters: writes the same HDF5 layout as the run
! folders' src/hdf5_logs.f90 (data [rows, columns] float64, column_names,
! column_is_int, header items as root attributes in creation order).

      module h5logs_io

      use hdf5
      use iso_fortran_env, only: int64, real64

      implicit none

      integer, parameter :: dp = real64
      integer, parameter :: history_chunk_bytes = 65536

      contains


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
      end subroutine create_file


      ! history: chunked with unlimited rows, so a resumed run (./re) can append
      ! profile: contiguous
      subroutine write_table(fid, names, is_int, vals, ncols, nrows, appendable, ierr)
         integer(HID_T), intent(in) :: fid
         character (len=*), intent(in) :: names(:)
         integer, intent(in) :: is_int(:)
         real(dp), intent(in) :: vals(:,:)   ! (ncols, nrows)
         integer, intent(in) :: ncols, nrows
         logical, intent(in) :: appendable
         integer, intent(out) :: ierr
         integer(HID_T) :: sid, did, pid
         integer(HSIZE_T) :: dims(2), maxdims(2), chunk(2)
         integer :: ierr2

         call write_columns_info(fid, names, is_int, ncols, ierr)
         if (ierr /= 0) return
         dims = [int(ncols, HSIZE_T), int(nrows, HSIZE_T)]
         if (appendable) then
            maxdims = [int(ncols, HSIZE_T), H5S_UNLIMITED_F]
            chunk = [int(ncols, HSIZE_T), int(max(1, history_chunk_bytes/(8*ncols)), HSIZE_T)]
            call h5screate_simple_f(2, dims, sid, ierr, maxdims)
            if (ierr /= 0) return
            call h5pcreate_f(H5P_DATASET_CREATE_F, pid, ierr)
            if (ierr == 0) call h5pset_chunk_f(pid, 2, chunk, ierr)
            if (ierr == 0) call h5dcreate_f(fid, 'data', H5T_IEEE_F64LE, sid, did, ierr, dcpl_id=pid)
            call h5pclose_f(pid, ierr2)
         else
            call h5screate_simple_f(2, dims, sid, ierr)
            if (ierr /= 0) return
            call h5dcreate_f(fid, 'data', H5T_IEEE_F64LE, sid, did, ierr)
         end if
         if (ierr == 0) then
            if (nrows > 0) call h5dwrite_f(did, H5T_NATIVE_DOUBLE, vals(1:ncols, 1:nrows), dims, ierr)
            call h5dclose_f(did, ierr2)
         end if
         call h5sclose_f(sid, ierr2)
      end subroutine write_table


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


      ! header item from an ASCII token: "quoted" -> string, integer -> int, else double
      subroutine attr_from_token(fid, name, tok, ierr)
         integer(HID_T), intent(in) :: fid
         character (len=*), intent(in) :: name, tok
         integer, intent(inout) :: ierr
         real(dp) :: x
         integer(int64) :: i8
         integer :: ios
         if (tok(1:1) == '"') then
            call attr_str(fid, name, tok(2:len_trim(tok)-1), ierr)
         else if (is_int_token(tok)) then
            read(tok, *, iostat=ios) i8
            call attr_int(fid, name, int(i8), ierr)
         else
            read(tok, *, iostat=ios) x
            if (ios /= 0) then
               call attr_str(fid, name, tok, ierr)
            else
               call attr_dbl(fid, name, x, ierr)
            end if
         end if
      end subroutine attr_from_token


      logical function is_int_token(tok)
         character (len=*), intent(in) :: tok
         is_int_token = (len_trim(tok) > 0 .and. verify(trim(tok), '+-0123456789') == 0)
      end function is_int_token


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
         if (ierr1 == 0 .and. .not. exists) then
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


      ! ------------------------------------------------------------ text helpers

      ! whitespace separated tokens, "quoted strings" kept whole
      subroutine split(line, toks, n)
         character (len=*), intent(in) :: line
         character (len=256), allocatable, intent(inout) :: toks(:)
         integer, intent(out) :: n
         integer :: i, L, start
         character (len=256), allocatable :: tmp(:)
         if (.not. allocated(toks)) allocate(toks(64))
         n = 0
         L = len_trim(line)
         i = 1
         do while (i <= L)
            if (line(i:i) == ' ' .or. line(i:i) == char(9)) then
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
                  if (line(i:i) == ' ' .or. line(i:i) == char(9)) exit
                  i = i + 1
               end do
            end if
            n = n + 1
            if (n > size(toks)) then
               allocate(tmp(2*size(toks)))
               tmp(1:size(toks)) = toks
               call move_alloc(tmp, toks)
            end if
            toks(n) = line(start:min(i-1, L))
         end do
      end subroutine split


      subroutine get_line(iu, line, ios)
         integer, intent(in) :: iu
         character (len=:), allocatable, intent(inout) :: line
         integer, intent(out) :: ios
         character (len=16384) :: chunk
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

      end module h5logs_io
