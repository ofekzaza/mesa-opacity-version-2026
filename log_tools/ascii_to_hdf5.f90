! ascii_to_hdf5: convert a MESA LOGS directory from ASCII to the HDF5 layout of
! src/hdf5_logs.f90.
!
!   ascii_to_hdf5 <LOGS dir> [<profile_final.data>]
!
! history.data -> history.h5, profile<N>.data -> profile<N>.h5 (and the optional
! final profile -> .h5 next to it).  profiles.index is kept; if it is missing it
! is rebuilt from the profile headers (model_number), priority 1.
! The ASCII files are not touched: verify with compare_logs, then delete them.

      program ascii_to_hdf5

      use h5logs_io

      implicit none

      character (len=4096) :: logs, final_name, fname, listfile
      character (len=256) :: entry
      integer :: ierr, iu, ios, nprof, k, pnum, mnum
      integer, allocatable :: pnums(:), mnums(:)
      logical :: exists

      if (command_argument_count() < 1) then
         write(*,'(a)') 'usage: ascii_to_hdf5 <LOGS dir> [<profile_final.data>]'
         stop 2
      end if
      call get_command_argument(1, logs)
      call h5open_f(ierr)

      call convert_file(trim(logs)//'/history.data', trim(logs)//'/history.h5', .true., mnum, ierr)
      if (ierr /= 0) stop 1

      ! profile<N>.data files
      listfile = trim(logs)//'/.ascii_to_hdf5_list'
      call execute_command_line('ls "'//trim(logs)//'" | grep -E "^profile[0-9]+\.data$" > "'// &
         trim(listfile)//'"')
      open(newunit=iu, file=trim(listfile), status='old', action='read')
      nprof = 0
      do
         read(iu, '(a)', iostat=ios) entry
         if (ios /= 0) exit
         nprof = nprof + 1
      end do
      rewind(iu)
      allocate(pnums(nprof), mnums(nprof))
      do k = 1, nprof
         read(iu, '(a)') entry
         read(entry(8:index(entry, '.data')-1), *) pnum
         pnums(k) = pnum
         write(fname,'(a,i0)') trim(logs)//'/profile', pnum
         call convert_file(trim(fname)//'.data', trim(fname)//'.h5', .false., mnums(k), ierr)
         if (ierr /= 0) stop 1
      end do
      close(iu, status='delete')

      inquire(file=trim(logs)//'/profiles.index', exist=exists)
      if (.not. exists .and. nprof > 0) call write_index(trim(logs)//'/profiles.index', nprof, mnums, pnums)

      if (command_argument_count() >= 2) then
         call get_command_argument(2, final_name)
         k = index(final_name, '.data', back=.true.)
         call convert_file(trim(final_name), final_name(1:k-1)//'.h5', .false., mnum, ierr)
         if (ierr /= 0) stop 1
      end if

      write(*,'(a,i0,a)') 'converted history + ', nprof, ' profiles in '//trim(logs)

      contains


      ! MESA ASCII: 1 header numbers, 2 header names, 3 header values, 4 blank,
      ! 5 column numbers, 6 column names, 7.. rows
      subroutine convert_file(ascii_name, h5_name, appendable, model_number, ierr)
         character (len=*), intent(in) :: ascii_name, h5_name
         logical, intent(in) :: appendable
         integer, intent(out) :: model_number, ierr
         character (len=:), allocatable :: line
         character (len=256), allocatable :: hnames(:), hvals(:), cnames(:), toks(:)
         real(dp), allocatable :: vals(:,:), tmp(:,:)
         integer, allocatable :: is_int(:)
         integer :: iu, ios, nh, nv, nc, nt, nrows, j
         integer(HID_T) :: fid

         model_number = -1
         open(newunit=iu, file=trim(ascii_name), status='old', action='read', iostat=ierr)
         if (ierr /= 0) then
            write(*,'(a)') 'cannot open '//trim(ascii_name)
            return
         end if
         call get_line(iu, line, ios)
         call get_line(iu, line, ios)
         call split(line, hnames, nh)
         call get_line(iu, line, ios)
         call split(line, hvals, nv)
         call get_line(iu, line, ios)
         call get_line(iu, line, ios)
         call get_line(iu, line, ios)
         call split(line, cnames, nc)
         if (ios /= 0 .or. nc == 0 .or. nh /= nv) then
            write(*,'(a)') 'bad MESA header in '//trim(ascii_name)
            ierr = -1
            close(iu)
            return
         end if

         allocate(is_int(nc), vals(nc, 1024))
         is_int = 0
         nrows = 0
         do
            call get_line(iu, line, ios)
            if (ios /= 0) exit
            if (len_trim(line) == 0) cycle
            if (nrows == 0) then
               call split(line, toks, nt)
               do j = 1, min(nt, nc)
                  if (is_int_token(toks(j))) is_int(j) = 1
               end do
            end if
            nrows = nrows + 1
            if (nrows > size(vals, 2)) then
               allocate(tmp(nc, 2*size(vals, 2)))
               tmp(:, 1:nrows-1) = vals(:, 1:nrows-1)
               call move_alloc(tmp, vals)
            end if
            read(line, *, iostat=ios) vals(:, nrows)
            if (ios /= 0) then
               write(*,'(a,i0,a)') 'cannot parse row ', nrows, ' of '//trim(ascii_name)
               ierr = -1
               close(iu)
               return
            end if
         end do
         close(iu)

         call create_file(h5_name, fid, ierr)
         if (ierr /= 0) then
            write(*,'(a)') 'cannot create '//trim(h5_name)
            return
         end if
         do j = 1, nh
            call attr_from_token(fid, hnames(j), hvals(j), ierr)
            if (trim(hnames(j)) == 'model_number') read(hvals(j), *, iostat=ios) model_number
         end do
         if (ierr == 0) call write_table(fid, cnames, is_int, vals, nc, nrows, appendable, ierr)
         call h5fclose_f(fid, ios)
         if (ierr /= 0) write(*,'(a)') 'failed writing '//trim(h5_name)
      end subroutine convert_file


      subroutine write_index(fname, n, mnums, pnums)
         character (len=*), intent(in) :: fname
         integer, intent(in) :: n
         integer, intent(inout) :: mnums(:), pnums(:)
         integer :: iu, i, j, t
         do i = 2, n   ! sort by model number
            do j = i, 2, -1
               if (mnums(j) >= mnums(j-1)) exit
               t = mnums(j); mnums(j) = mnums(j-1); mnums(j-1) = t
               t = pnums(j); pnums(j) = pnums(j-1); pnums(j-1) = t
            end do
         end do
         open(newunit=iu, file=trim(fname), action='write')
         if (n == 1) then
            write(iu, *) n, 'model.    lines hold model number, priority, and profile number.'
         else
            write(iu, *) n, 'models.    lines hold model number, priority, and profile number.'
         end if
         do i = 1, n
            write(iu, *) mnums(i), 1, pnums(i)
         end do
         close(iu)
         write(*,'(a)') 'rebuilt '//trim(fname)//' from the profile headers'
      end subroutine write_index

      end program ascii_to_hdf5
