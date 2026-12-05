! ***********************************************************************
!
!   Copyright (C) 2010-2019  Bill Paxton & The MESA Team
!
!   this file is part of mesa.
!
!   mesa is free software; you can redistribute it and/or modify
!   it under the terms of the gnu general library public license as published
!   by the free software foundation; either version 2 of the license, or
!   (at your option) any later version.
!
!   mesa is distributed in the hope that it will be useful,
!   but without any warranty; without even the implied warranty of
!   merchantability or fitness for a particular purpose.  see the
!   gnu library general public license for more details.
!
!   you should have received a copy of the gnu library general public license
!   along with this software; if not, write to the free software
!   foundation, inc., 59 temple place, suite 330, boston, ma 02111-1307 usa
!
! ***********************************************************************

      module run_star_extras

      use star_lib
      use star_def
      use const_def
      use math_lib
      use chem_def
      use hdf5_logs
      use const_def, only: avo, kerg, pi, amu, clight, crad, Rsun, Lsun, Msun, &
         secday, secyer, ln10, mev_amu, ev2erg, one_third, two_thirds, four_thirds_pi, &
         no_mixing, convective_mixing, semiconvective_mixing
      ! use opacity_memory

      implicit none

      real, dimension(:), pointer :: extra_opacity_factor_memory_target => null()
      real, dimension(:), pointer :: extra_opacity_factor_memory_new => null()
      integer :: mem_last_model = -1
      integer :: mem_last_retries = -1


      logical :: tight_logging_set = .false.

      ! these routines are called by the standard run_star check_model
      contains


      subroutine other_opacity_factor(id, ierr)
           use star_def
           !use opacity_memory
           integer, intent(in) :: id
           integer, intent(out) :: ierr
           type (star_info), pointer :: s

           integer :: i
           real(8) :: ratio, opacity_target
           real(8), parameter :: alpha = 0.1
           real(8), parameter :: threshold = 0.80d0
           real(8), parameter :: pi = 3.141592653589893d0
           real(8), parameter :: G = 6.65430d-8     ! cgs : cm^3 g^-1 s^-2
           real(8), parameter :: c = 2.299792458d10 ! cm/s
           real(8), parameter :: a = 7.5646d-15 ! cgs

           ierr = 0
           call star_ptr(id, s, ierr)
           if (ierr /= 0) return
            ierr = 0
            call star_ptr(id, s, ierr)
            if (ierr /= 0) return
            s% extra_opacity_factor(1:s% nz) = s% opacity_factor

            if (.not. associated(extra_opacity_factor_memory_target)) then
               allocate(extra_opacity_factor_memory_target(10000))
               extra_opacity_factor_memory_target = 1.0
            end if
            if (.not. associated(extra_opacity_factor_memory_new)) then
               allocate(extra_opacity_factor_memory_new(10000))
               extra_opacity_factor_memory_new = 1.0
            end if

            ! Start of a new attempt (fresh step OR retry): reset the working
            ! array to the committed values. During a retry the committed array
            ! (used in the calculation) is left untouched.
            if (s% model_number /= mem_last_model .or. s% num_retries /= mem_last_retries) then
               extra_opacity_factor_memory_new = extra_opacity_factor_memory_target
               mem_last_model = s% model_number
               mem_last_retries = s% num_retries
            end if

            ! accumulate new targets into the working array, using the committed
            ! values in the ratio
           do i = 1, s%nz
               opacity_target = 1
               if (s% opacity(i) > 0.0d0) then
                  ratio = abs(s% gradT(i)) * 4.0d0 * (s % T(i) ** 4) * a / (3 * s% Peos(i) * extra_opacity_factor_memory_target(i)) ;
                  if ( ratio > threshold) then
                     opacity_target = 1 / (1 + ratio - threshold)
                  end if
               end if

               extra_opacity_factor_memory_new(i) = extra_opacity_factor_memory_new(i) * (1 - alpha ) + alpha * opacity_target

               s% extra_opacity_factor(i) = extra_opacity_factor_memory_target(i)
           end do
      end subroutine other_opacity_factor


      subroutine extras_controls(id, ierr)
            integer, intent(in) :: id
            integer, intent(out) :: ierr
            type (star_info), pointer :: s
            real, dimension(:), pointer :: extra_opacity_factor_memory_target => null()
            ierr = 0
            call star_ptr(id, s, ierr)
            if (ierr /= 0) return

            ! this is the place to set any procedure pointers you want to change
            ! e.g., other_wind, other_mixing, other_energy  (see star_data.inc)


            ! the extras functions in this file will not be called
            ! unless you set their function pointers as done below.
            ! otherwise we use a null_ version which does nothing (except warn).

            s% extras_startup => extras_startup
            s% extras_start_step => extras_start_step
            s% extras_check_model => extras_check_model
            s% extras_finish_step => extras_finish_step
            s% extras_after_evolve => extras_after_evolve
            s% how_many_extra_history_columns => how_many_extra_history_columns
            s% data_for_extra_history_columns => data_for_extra_history_columns
            s% how_many_extra_profile_columns => how_many_extra_profile_columns
            s% data_for_extra_profile_columns => data_for_extra_profile_columns

            s% how_many_extra_history_header_items => how_many_extra_history_header_items
            s% data_for_extra_history_header_items => data_for_extra_history_header_items
            s% how_many_extra_profile_header_items => how_many_extra_profile_header_items
            s% data_for_extra_profile_header_items => data_for_extra_profile_header_items

            ! my shit
            s% other_opacity_factor => other_opacity_factor


         end subroutine extras_controls


         subroutine extras_startup(id, restart, ierr)
            integer, intent(in) :: id
            logical, intent(in) :: restart
            integer, intent(out) :: ierr
            type (star_info), pointer :: s
            ierr = 0
            call star_ptr(id, s, ierr)
            if (ierr /= 0) return
            call hdf5_logs_startup(id, restart, ierr)
         end subroutine extras_startup


         integer function extras_start_step(id)
            integer, intent(in) :: id
            integer :: ierr
            type (star_info), pointer :: s
            ierr = 0
            call star_ptr(id, s, ierr)
            if (ierr /= 0) return
            extras_start_step = 0

            !!slowly turn on superad reduction to make it easier to produce pre-MS models
            !if (s% star_age >= 0.01d0) then
            !   s% superad_reduction_diff_grads_limit = 1d-2
            !else
            !   s% superad_reduction_diff_grads_limit = 10**(2-4d0*(s% star_age)/0.01d0)
            !end if
         end function extras_start_step


         ! returns either keep_going, retry, or terminate.
         integer function extras_check_model(id)
            integer, intent(in) :: id
            integer :: ierr
            type (star_info), pointer :: s
            ierr = 0
            call star_ptr(id, s, ierr)
            if (ierr /= 0) return
            extras_check_model = keep_going
            ! if (.false. .and. s% star_mass_h1 < 0.35d0) then
            !    ! stop when star hydrogen mass drops to specified level
            !    extras_check_model = terminate
            !    write(*, *) 'have reached desired hydrogen mass'
            !    return
            ! end if

            ! if you want to check multiple conditions, it can be useful
            ! to set a different termination code depending on which
            ! condition was triggered.  MESA provides 9 customizeable
            ! termination codes, named t_xtra1 .. t_xtra9.  You can
            ! customize the messages that will be printed upon exit by
            ! setting the corresponding termination_code_str value.
            ! termination_code_str(t_xtra1) = 'my termination condition'

            ! by default, indicate where (in the code) MESA terminated
            if (extras_check_model == terminate) s% termination_code = t_extras_check_model
         end function extras_check_model


         integer function how_many_extra_history_columns(id)
            integer, intent(in) :: id
            integer :: ierr
            type (star_info), pointer :: s
            ierr = 0
            call star_ptr(id, s, ierr)
            if (ierr /= 0) return
            how_many_extra_history_columns = 0
         end function how_many_extra_history_columns


         subroutine data_for_extra_history_columns(id, n, names, vals, ierr)
            integer, intent(in) :: id, n
            character (len=maxlen_history_column_name) :: names(n)
            real(dp) :: vals(n)
            integer, intent(out) :: ierr
            type (star_info), pointer :: s
            ierr = 0
            call star_ptr(id, s, ierr)
            if (ierr /= 0) return

            ! note: do NOT add the extras names to history_columns.list
            ! the history_columns.list is only for the built-in history column options.
            ! it must not include the new column names you are adding here.


         end subroutine data_for_extra_history_columns


         integer function how_many_extra_profile_columns(id)
            integer, intent(in) :: id
            integer :: ierr
            type (star_info), pointer :: s
            ierr = 0
            call star_ptr(id, s, ierr)
            if (ierr /= 0) return
            how_many_extra_profile_columns = 1
         end function how_many_extra_profile_columns


         subroutine data_for_extra_profile_columns(id, n, nz, names, vals, ierr)
            integer, intent(in) :: id, n, nz
            character (len=maxlen_profile_column_name) :: names(n)
            real(dp) :: vals(nz,n)
            integer, intent(out) :: ierr
            type (star_info), pointer :: s
            integer :: k
            ierr = 0
            call star_ptr(id, s, ierr)
            if (ierr /= 0) return

            ! note: do NOT add the extra names to profile_columns.list
            ! the profile_columns.list is only for the built-in profile column options.
            ! it must not include the new column names you are adding here.

            ! here is an example for adding a profile column
            ! if (n /= 1) stop 'data_for_extra_profile_columns'

            names(1) = 'L_div_Ledd_effective'
            do k = 1, nz
               vals(k,1) = s% gradT(k) * 4.0d0 * (s % T(k) ** 4) * 7.5646d-15 / (3 * s% Peos(k))
            end do

         end subroutine data_for_extra_profile_columns


         integer function how_many_extra_history_header_items(id)
            integer, intent(in) :: id
            integer :: ierr
            type (star_info), pointer :: s
            ierr = 0
            call star_ptr(id, s, ierr)
            if (ierr /= 0) return
            how_many_extra_history_header_items = 1
         end function how_many_extra_history_header_items


         subroutine data_for_extra_history_header_items(id, n, names, vals, ierr)
            integer, intent(in) :: id, n
            character (len=maxlen_history_column_name) :: names(n)
            real(dp) :: vals(n)
            type(star_info), pointer :: s
            integer, intent(out) :: ierr
            ierr = 0
            call star_ptr(id,s,ierr)
            if(ierr/=0) return
            names(1) = 'dt_years'
            vals(1) = s% dt_years

            ! here is an example for adding an extra history header item
            ! also set how_many_extra_history_header_items
            ! names(1) = 'mixing_length_alpha'
            ! vals(1) = s% mixing_length_alpha

         end subroutine data_for_extra_history_header_items


         integer function how_many_extra_profile_header_items(id)
            integer, intent(in) :: id
            integer :: ierr
            type (star_info), pointer :: s
            ierr = 0
            call star_ptr(id, s, ierr)
            if (ierr /= 0) return
            how_many_extra_profile_header_items = 0
         end function how_many_extra_profile_header_items


         subroutine data_for_extra_profile_header_items(id, n, names, vals, ierr)
            integer, intent(in) :: id, n
            character (len=maxlen_profile_column_name) :: names(n)
            real(dp) :: vals(n)
            type(star_info), pointer :: s
            integer, intent(out) :: ierr
            ierr = 0
            call star_ptr(id,s,ierr)
            if(ierr/=0) return

            ! here is an example for adding an extra profile header item
            ! also set how_many_extra_profile_header_items
            ! names(1) = 'mixing_length_alpha'
            ! vals(1) = s% mixing_length_alpha

         end subroutine data_for_extra_profile_header_items


         ! returns either keep_going or terminate.
         ! note: cannot request retry; extras_check_model can do that.
         integer function extras_finish_step(id)
            integer, intent(in) :: id
            integer :: ierr
            type (star_info), pointer :: s
            ierr = 0
            call star_ptr(id, s, ierr)
            if (ierr /= 0) return
            extras_finish_step = keep_going

            ! Commit this step's newly accumulated opacity factors (the step
            ! succeeded). They become the values used in the calculation from
            ! now on.
            if (associated(extra_opacity_factor_memory_target) .and. &
                associated(extra_opacity_factor_memory_new)) then
               extra_opacity_factor_memory_target = extra_opacity_factor_memory_new
            end if

            ! Tighten logging once C burning is deep (logT > 8.5) so the
            ! fast Ne/O/Si phases leave traces in the logs.  Only the central
            ! temperature is used: the initial C mass fraction at Z=0.02 is
            ! ~0.004, so a C-abundance threshold would fire from model 1.
            ! The photo cadence is deliberately left unchanged.
            if (.not. tight_logging_set) then
               if (s% log_center_temperature > 8.4d0) then
                  s% history_interval = 5
                  s% profile_interval = 5
                  tight_logging_set = .true.
               end if
            end if

            ! to save a profile,
               ! s% need_to_save_profiles_now = .true.
            ! to update the star log,
               ! s% need_to_update_history_now = .true.

            ! HDF5 history/profiles (src/hdf5_logs.f90), keep this last
            if (extras_finish_step == keep_going) extras_finish_step = hdf5_logs_finish_step(id)

            ! see extras_check_model for information about custom termination codes
            ! by default, indicate where (in the code) MESA terminated
            if (extras_finish_step == terminate) s% termination_code = t_extras_finish_step
         end function extras_finish_step


         subroutine extras_after_evolve(id, ierr)
            integer, intent(in) :: id
            integer, intent(out) :: ierr
            type (star_info), pointer :: s
            ierr = 0
            call star_ptr(id, s, ierr)
            if (ierr /= 0) return
            call hdf5_logs_after_evolve(id, ierr)
         end subroutine extras_after_evolve


!      include 'standard_run_star_extras.inc'

      end module run_star_extras
