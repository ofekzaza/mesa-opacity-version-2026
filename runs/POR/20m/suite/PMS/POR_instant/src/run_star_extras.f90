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
      use auto_diff
      use const_def, only: avo, kerg, pi, amu, clight, crad, Rsun, Lsun, Msun, &
         secday, secyer, ln10, mev_amu, ev2erg, one_third, two_thirds, four_thirds_pi, &
         no_mixing, convective_mixing, semiconvective_mixing

      implicit none

      ! ------------------------------------------------------------------
      ! POR: porosity-motivated opacity reduction, applied inside MESA's
      ! convection call (other_mlt_results). One hook, two schemes:
      !
      !   POR_instant   x_ctrl(4) = N_tau = 0    no memory
      !   POR_relax     x_ctrl(4) = N_tau = 30   the factor relaxes toward the
      !                                          law with a response time
      !
      ! The law: factor = law(Gamma_true), where Gamma_true is the radiative
      ! flux the face carries AFTER the reduction, measured against the
      ! unreduced Eddington limit. Because convection reacts to the reduced
      ! opacity, the factor is found by a search (self-consistent factor).
      !
      !   por_mlt_results      the hook
      !   por_store_table      once per accepted step: remember the applied factor
      !   por_photo_write/read keep the remembered factor across restarts
      ! ------------------------------------------------------------------

      ! Per-face records, one value per face k. Written by por_mlt_results
      ! (element k only), read by the columns and by por_store_table. Allocated
      ! and reset in extras_startup and extras_start_step, never inside the hook.
      real(dp), allocatable :: por_f(:)            ! factor applied at the face (1 where inactive)
      real(dp), allocatable :: por_Gamma0(:)       ! Eddington ratio before the reduction
      real(dp), allocatable :: por_Gamma_after(:)  ! Eddington ratio of the returned result
      real(dp), allocatable :: por_f_closed(:)     ! the closed-form factor law(Gamma0)
      real(dp), allocatable :: por_s(:)            ! gate*thick (0 where not evaluated)
      real(dp), allocatable :: por_lag(:)          ! applied factor - law(Gamma_after/factor)
      real(dp), allocatable :: por_dhdf(:)         ! slope of the search function at the root (1 where no search)
      integer, allocatable :: por_iters(:)         ! search evaluations (0: no search, < 0: tolerance not reached)

      ! The remembered factor (N_tau > 0 only): a table over depth, one entry per
      ! face of the last accepted step. Only por_store_table and por_photo_read
      ! change it.
      integer :: tab_n = 0
      real(dp), allocatable :: tab_logdepth(:), tab_F(:)

      ! The search. por_slot is a derivative slot of MESA's auto_diff type that
      ! MESA does not use (xtra2). The hook puts d/d(factor) there, so that one
      ! convection call gives the search function and its slope.
      integer, parameter :: por_slot = i_xtra2_00
      real(dp), parameter :: por_tol = 1d-10       ! search ends when |h| <= por_tol
      integer, parameter :: por_max_evals = 60     ! cap on convection calls in one search
      real(dp), parameter :: por_dhdf_min = 1d-6   ! floor on the slope used for the derivatives

      logical :: tight_logging_set = .false.

      ! these routines are called by the standard run_star check_model
      contains


      ! The law (plain numbers): factor as a function of the Eddington ratio G.
      ! sgate = gate*thick weakens the reduction where porosity cannot work.
      real(dp) function por_law(G, sgate, Gamma_c)
         real(dp), intent(in) :: G, sgate, Gamma_c
         if (G > Gamma_c) then
            por_law = 1d0 - sgate*(1d0 - 1d0/(1d0 + G - Gamma_c))
         else
            por_law = 1d0
         end if
      end function por_law


      ! The hook. MESA calls it whenever it needs the temperature gradient at face k
      ! (a cell boundary). It is called inside an OpenMP loop (no allocation, no
      ! shared scalars, only element k of the module arrays is written), and also
      ! with k = 0, which is not a face (no array indexing then, and no memory).
      !
      ! In words:
      !  1. MESA's normal convection call, with the normal opacity. It gives the
      !     Eddington ratio with no porosity, Gamma0.
      !  2. If Gamma0 is at or below the threshold, and no reduction is remembered
      !     for this depth, the normal result stands (factor 1).
      !  3. Otherwise find the factor f that solves
      !        f = F_old + w*( law(Gamma_after(f)/f) - F_old )
      !     where Gamma_after(f) is the ratio MESA's convection call returns when
      !     the opacity and the radiative gradient are both multiplied by f.
      !     Without memory (N_tau = 0, or a step much longer than the response
      !     time) w = 1 and this is f = law(Gamma_after(f)/f).
      !     In a face that is radiative before and after, the closed form
      !     law(Gamma0) is already the solution, and no search is made.
      !  4. Return the convection result for that f. The derivatives of f with
      !     respect to the structure go with it (auto_diff), so MESA solves the
      !     reduction together with the structure.
      subroutine por_mlt_results(id, k, MLT_option, &
            r, L, T, P, opacity, rho, dV, chiRho, chiT, Cp, gradr, grada, scale_height, &
            iso, XH1, cgrav, m, gradL_composition_term, mixing_length_alpha, &
            alpha_semiconvection, thermohaline_coeff, &
            mixing_type, gradT, Y_face, conv_vel, D, Gamma, energy, ierr)
         integer, intent(in) :: id, k
         character (len=*), intent(in) :: MLT_option
         type(auto_diff_real_star_order1), intent(in) :: &
            r, L, T, P, opacity, rho, dV, chiRho, chiT, Cp, gradr, grada, scale_height, energy
         integer, intent(in) :: iso
         real(dp), intent(in) :: XH1, cgrav, m, gradL_composition_term, &
            mixing_length_alpha, alpha_semiconvection, thermohaline_coeff
         integer, intent(out) :: mixing_type
         type(auto_diff_real_star_order1), intent(out) :: gradT, Y_face, conv_vel, D, Gamma
         integer, intent(out) :: ierr
         type (star_info), pointer :: s
         type(auto_diff_real_star_order1) :: Gamma0, f0, dtau, thick, y, gate, f, &
            f_closed, sgate, w, tau, f_try, f_c, Gamma_true, h
         real(dp) :: Gamma_c, tau_star, y_c, N_tau, F_old, a, b, x, xn, hx, dh, dhdf, &
            Gamma_after, step, step_old
         integer :: mixing_type_0, n_eval
         logical :: memory, relax, a_known, converged

         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return
         Gamma_c  = s% x_ctrl(1)   ! threshold Eddington ratio
         tau_star = s% x_ctrl(2)   ! surface fade: optical depth of one scale height
         y_c      = s% x_ctrl(3)   ! deep gate: diffusion time / sound-crossing time
         N_tau    = s% x_ctrl(4)   ! response time, in sound crossings of a scale height (0: none)

         ! 1. MESA's normal convection call, with the normal opacity.
         !    (The public wrapper hands dV = 0 and energy = 0 to MESA. TDC uses them only
         !    through TDC_alpha_Pt, default 0, and use_TDC_enthalpy_flux_limiter, default
         !    off, so this is MESA's default result. The null test checks it.)
         call star_mlt_results(id, k, MLT_option, &
            r, L, T, P, opacity, rho, chiRho, chiT, Cp, gradr, grada, scale_height, &
            iso, XH1, cgrav, m, gradL_composition_term, mixing_length_alpha, &
            alpha_semiconvection, thermohaline_coeff, &
            mixing_type, gradT, Y_face, conv_vel, D, Gamma, ierr)
         if (ierr /= 0) return
         mixing_type_0 = mixing_type

         ! 2. Eddington ratio with no porosity: the radiative push on the gas divided by
         !    gravity, L_rad/L_Edd = 4 (Prad/P) gradT. It keeps its sign (no abs):
         !    where T rises outward the radiative force points inward.
         Gamma0 = 4d0*(crad*pow4(T)/3d0)/P*gradT

         ! The factor remembered for this depth (1 without memory).
         memory = (N_tau > 0d0 .and. k >= 1 .and. s% dt > 0d0)
         F_old = 1d0
         if (memory) F_old = por_table_value(s, k)

         ! 3. At or below the threshold, with nothing remembered, the normal result
         !    stands (f = 1).
         f = 1d0
         f_closed = 1d0
         sgate = 0d0
         n_eval = 0
         converged = .true.
         dhdf = 1d0
         if (Gamma0% val > Gamma_c .or. F_old < 1d0) then

            ! 4. Weaken the reduction where porosity cannot work.
            !    Near the surface: if one pressure scale height is nearly transparent
            !    (optical depth dtau well below tau_star), clumps cannot shadow each
            !    other, and the reduction fades out.
            dtau = opacity*rho*scale_height
            thick = dtau/(dtau + tau_star)
            !    Deep inside: if radiation needs longer to diffuse across a scale height
            !    (about dtau*H/c) than sound needs to cross it (H/cs), it cannot escape
            !    around the clumps, and the reduction is switched off. y = dtau*cs/c.
            y = dtau*sqrt(P/rho)/clight
            gate = 1d0/(1d0 + pow2(y/y_c))
            sgate = gate*thick

            ! 5. The closed form: the law at the unreduced ratio (Ofek's formula with
            !    the gates). It is the solution wherever the face is radiative.
            if (Gamma0% val > Gamma_c) then
               f0 = 1d0/(1d0 + Gamma0 - Gamma_c)
               f_closed = 1d0 - gate*thick*(1d0 - f0)
            end if

            ! 6. Memory: the fraction w of the gap to the law that is closed in this
            !    step. Response time tau = N_tau sound crossings of a scale height.
            !    The sound speed is MESA's adiabatic one at the face; its derivatives
            !    are those of sqrt(P/rho) (gamma1 taken as constant). w is exactly 1
            !    when the step is much longer than tau, and then the memory plays no role.
            relax = .false.
            w = 1d0
            f_try = f_closed
            if (memory) then
               tau = N_tau*scale_height/(s% csound_face(k)*sqrt((P/rho)/(P% val/rho% val)))
               w = 1d0 - exp(-s% dt/tau)
               relax = (w% val < 1d0)
               if (relax) f_try = F_old + w*(f_closed - F_old)
            end if

            if (.not. s% x_logical_ctrl(1)) then

               ! Search switched off: the closed form (with memory, blended with the
               ! remembered factor). Convection call again, with the opacity and the
               ! radiative gradient both multiplied by f (gradr is proportional to the
               ! opacity, so this is one change, not two).
               f = f_try
               call star_mlt_results(id, k, MLT_option, &
                  r, L, T, P, f*opacity, rho, chiRho, chiT, Cp, f*gradr, grada, scale_height, &
                  iso, XH1, cgrav, m, gradL_composition_term, mixing_length_alpha, &
                  alpha_semiconvection, thermohaline_coeff, &
                  mixing_type, gradT, Y_face, conv_vel, D, Gamma, ierr)
               if (ierr /= 0) return

            else if (f_try% val < 1d0) then

               ! 7. The search. We look for the zero of
               !       h(f) = f - F_old - w*( law(Gamma_after(f)/f) - F_old )
               !    At f = 1, h >= 0 always. At the lower end a = law at the fully
               !    radiative ratio (with memory: the smaller of that and F_old), h <= 0,
               !    because convection can only lower the radiative flux.
               !    Safeguarded Newton: every point costs one
               !    convection call, which returns h and, in the spare slot, dh/df.
               !    The first point is the closed-form guess f_try.
               if (r% d1Array(por_slot) /= 0d0 .or. L% d1Array(por_slot) /= 0d0 .or. &
                   T% d1Array(por_slot) /= 0d0 .or. P% d1Array(por_slot) /= 0d0 .or. &
                   opacity% d1Array(por_slot) /= 0d0 .or. rho% d1Array(por_slot) /= 0d0 .or. &
                   chiRho% d1Array(por_slot) /= 0d0 .or. chiT% d1Array(por_slot) /= 0d0 .or. &
                   Cp% d1Array(por_slot) /= 0d0 .or. gradr% d1Array(por_slot) /= 0d0 .or. &
                   grada% d1Array(por_slot) /= 0d0 .or. scale_height% d1Array(por_slot) /= 0d0) then
                  write(*,'(a,i8)') 'POR ERROR: the auto_diff slot of the search is in use by MESA, face', k
                  ierr = -1
                  return
               end if

               b = 1d0
               a = por_law(4d0*(crad*pow4(T% val)/3d0)/P% val*gradr% val, sgate% val, Gamma_c)
               if (relax) a = min(F_old, a)
               a_known = .false.   ! a is the expected lower end; h is not evaluated there yet
               converged = .false.
               step = 1d0          ! size of the last step and of the one before
               step_old = 1d0
               f_c = f_try
               do
                  x = f_c% val
                  f_c% d1Array(por_slot) = 1d0
                  n_eval = n_eval + 1
                  call star_mlt_results(id, k, MLT_option, &
                     r, L, T, P, f_c*opacity, rho, chiRho, chiT, Cp, f_c*gradr, grada, scale_height, &
                     iso, XH1, cgrav, m, gradL_composition_term, mixing_length_alpha, &
                     alpha_semiconvection, thermohaline_coeff, &
                     mixing_type, gradT, Y_face, conv_vel, D, Gamma, ierr)
                  if (ierr /= 0) return

                  ! Radiative before and after: the closed-form guess is the solution.
                  ! This is the old POR_instant result, at the old cost (two calls).
                  if (n_eval == 1 .and. mixing_type_0 == no_mixing .and. mixing_type == no_mixing) then
                     f = f_try
                     gradT% d1Array(por_slot) = 0d0
                     Y_face% d1Array(por_slot) = 0d0
                     conv_vel% d1Array(por_slot) = 0d0
                     D% d1Array(por_slot) = 0d0
                     Gamma% d1Array(por_slot) = 0d0
                     n_eval = 0
                     converged = .true.
                     exit
                  end if

                  ! h at this point. Gamma_true: the radiative flux actually carried,
                  ! against the unreduced Eddington limit.
                  Gamma_true = 4d0*(crad*pow4(T)/3d0)/P*gradT/f_c
                  if (Gamma_true% val > Gamma_c) then
                     h = 1d0 - sgate*(1d0 - 1d0/(1d0 + Gamma_true - Gamma_c))
                  else
                     h = 1d0
                  end if
                  if (relax) h = F_old + w*(h - F_old)
                  h = f_c - h
                  hx = h% val
                  dh = h% d1Array(por_slot)

                  if (abs(hx) <= por_tol) then
                     converged = .true.
                     exit
                  end if
                  if (n_eval >= por_max_evals) exit

                  ! keep the root between a and b
                  if (hx > 0d0) then
                     b = x
                     if (.not. a_known .and. b <= a) then
                        ! h > 0 at the expected lower end: look further down
                        a = 0.5d0*b
                        if (a < 1d-12) exit
                     end if
                  else
                     a = x
                     a_known = .true.
                  end if
                  if (b - a <= 4d0*epsilon(1d0)*b) exit   ! a jump in h, or the limit of precision

                  ! next point: the Newton step if it stays inside and is less than half
                  ! the step before last (Newton is converging), else the midpoint
                  xn = -1d0
                  if (dh > 0d0) xn = x - hx/dh
                  if (.not. a_known .and. xn <= a .and. dh > 0d0) then
                     xn = a   ! try the expected lower end itself
                  else if (.not. (xn > a .and. xn < b)) then
                     xn = 0.5d0*(a + b)
                  else if (abs(xn - x) > 0.5d0*step_old) then
                     xn = 0.5d0*(a + b)
                  end if
                  step_old = step
                  step = abs(xn - x)
                  f_c = xn
               end do

               if (n_eval > 0) then
                  ! 8. Derivatives of the solution: one Newton step from the last point,
                  !    in auto_diff. h carries the derivatives with respect to the
                  !    structure; dh/df is the plain number from the spare slot. If the
                  !    search did not reach the tolerance, or the slope is not positive,
                  !    the value is left where the search ended.
                  dhdf = dh
                  if (.not. (dhdf > por_dhdf_min)) then
                     dhdf = por_dhdf_min
                     h% val = 0d0
                  end if
                  if (.not. converged) h% val = 0d0
                  f = f_c - h/dhdf
                  f% d1Array(por_slot) = 0d0
                  ! 9. The result MESA gets: the convection call with the solution. It is
                  !    the last call for this face, so the per-face side records of
                  !    MESA's routine (tdc_num_iters, dvc_dt_TDC, superad_reduction_factor)
                  !    belong to it.
                  call star_mlt_results(id, k, MLT_option, &
                     r, L, T, P, f*opacity, rho, chiRho, chiT, Cp, f*gradr, grada, scale_height, &
                     iso, XH1, cgrav, m, gradL_composition_term, mixing_length_alpha, &
                     alpha_semiconvection, thermohaline_coeff, &
                     mixing_type, gradT, Y_face, conv_vel, D, Gamma, ierr)
                  if (ierr /= 0) return
               end if

            end if
         end if

         ! Records. k = 0 is not a face, and the arrays do not exist yet while the
         ! starting model is loaded.
         if (k >= 1 .and. allocated(por_f)) then
            if (k <= size(por_f)) then
               Gamma_after = 4d0*(crad*pow4(T% val)/3d0)/P% val*gradT% val
               por_f(k) = f% val
               por_Gamma0(k) = Gamma0% val
               por_Gamma_after(k) = Gamma_after
               por_f_closed(k) = f_closed% val
               por_s(k) = sgate% val
               por_lag(k) = f% val - por_law(Gamma_after/f% val, sgate% val, Gamma_c)
               por_dhdf(k) = dhdf
               if (converged) then
                  por_iters(k) = n_eval
               else
                  por_iters(k) = -n_eval
               end if
            end if
         end if
      end subroutine por_mlt_results


      ! Depth of face k for the table: log10 of the mass above the face (g).
      ! Face 1 has no mass above it; it is given half of the first cell.
      real(dp) function por_face_logdepth(s, k)
         type (star_info), pointer :: s
         integer, intent(in) :: k
         if (k <= 1) then
            por_face_logdepth = log10(0.5d0*s% xmstar*s% dq(1))
         else
            por_face_logdepth = log10(s% xmstar*sum(s% dq(1:k-1)))
         end if
      end function por_face_logdepth


      ! The remembered factor at the depth of face k: linear interpolation in
      ! log10(depth), end values outside the stored range, 1 if nothing is stored.
      ! Only reads the table (it is called from the hook, inside the OpenMP loop).
      real(dp) function por_table_value(s, k)
         type (star_info), pointer :: s
         integer, intent(in) :: k
         integer :: lo, hi, mid
         real(dp) :: x, t
         por_table_value = 1d0
         if (tab_n == 0) return
         x = por_face_logdepth(s, k)
         if (x <= tab_logdepth(1)) then
            por_table_value = tab_F(1)
         else if (x >= tab_logdepth(tab_n)) then
            por_table_value = tab_F(tab_n)
         else
            lo = 1
            hi = tab_n
            do while (hi - lo > 1)   ! tab_logdepth(lo) <= x < tab_logdepth(hi)
               mid = (lo + hi)/2
               if (tab_logdepth(mid) <= x) then
                  lo = mid
               else
                  hi = mid
               end if
            end do
            t = (x - tab_logdepth(lo))/(tab_logdepth(hi) - tab_logdepth(lo))
            ! this form returns exactly 1 between two entries that are 1
            por_table_value = tab_F(lo) + t*(tab_F(hi) - tab_F(lo))
         end if
         por_table_value = min(1d0, por_table_value)
      end function por_table_value


      ! Once per accepted step (from extras_finish_step, N_tau > 0 only): remember
      ! the factor each face ended the step with, together with the face's depth.
      ! Retries do not come here, so they see the same table.
      subroutine por_store_table(s)
         type (star_info), pointer :: s
         integer :: k, nz
         nz = s% nz
         if (.not. allocated(por_f)) return
         if (nz > size(por_f)) return
         if (allocated(tab_F)) then
            if (size(tab_F) < nz) deallocate(tab_logdepth, tab_F)
         end if
         if (.not. allocated(tab_F)) allocate(tab_logdepth(2*nz + 1000), tab_F(2*nz + 1000))
         do k = 1, nz
            tab_logdepth(k) = por_face_logdepth(s, k)
            tab_F(k) = por_f(k)
         end do
         tab_n = nz
      end subroutine por_store_table


      ! The table goes into every photo (N_tau > 0 only), so that a restart
      ! continues with the same factor. MESA reads the photo before extras_startup.
      subroutine por_photo_write(id, iounit)
         integer, intent(in) :: id, iounit
         write(iounit) tab_n
         if (tab_n > 0) write(iounit) tab_logdepth(1:tab_n), tab_F(1:tab_n)
      end subroutine por_photo_write


      subroutine por_photo_read(id, iounit, ierr)
         integer, intent(in) :: id, iounit
         integer, intent(out) :: ierr
         integer :: n
         ierr = 0
         read(iounit, iostat=ierr) n
         if (ierr /= 0) return
         if (n > 0) then
            if (allocated(tab_F)) then
               if (size(tab_F) < n) deallocate(tab_logdepth, tab_F)
            end if
            if (.not. allocated(tab_F)) allocate(tab_logdepth(2*n + 1000), tab_F(2*n + 1000))
            read(iounit, iostat=ierr) tab_logdepth(1:n), tab_F(1:n)
            if (ierr /= 0) return
         end if
         tab_n = n
      end subroutine por_photo_read


      ! Make sure the per-face records exist and reset them. They get room for
      ! four times the current mesh, because the remesh comes after extras_start_step.
      subroutine por_setup_arrays(s)
         type (star_info), pointer :: s
         if (allocated(por_f)) then
            if (size(por_f) < 2*s% nz) deallocate(por_f, por_Gamma0, por_Gamma_after, &
               por_f_closed, por_s, por_lag, por_dhdf, por_iters)
         end if
         if (.not. allocated(por_f)) allocate(por_f(4*s% nz), por_Gamma0(4*s% nz), &
            por_Gamma_after(4*s% nz), por_f_closed(4*s% nz), por_s(4*s% nz), &
            por_lag(4*s% nz), por_dhdf(4*s% nz), por_iters(4*s% nz))
         por_f = 1d0
         por_Gamma0 = 0d0
         por_Gamma_after = 0d0
         por_f_closed = 1d0
         por_s = 0d0
         por_lag = 0d0
         por_dhdf = 1d0
         por_iters = 0
      end subroutine por_setup_arrays


      subroutine extras_controls(id, ierr)
            integer, intent(in) :: id
            integer, intent(out) :: ierr
            type (star_info), pointer :: s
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

            ! POR (switched on by use_other_mlt_results in inlist_project).
            ! Its parameters are x_ctrl(1:4) and x_logical_ctrl(1); refuse to run
            ! without them. N_tau = 0 is POR_instant, N_tau > 0 is POR_relax.
            s% other_mlt_results => por_mlt_results
            if (s% use_other_mlt_results) then
               write(*,'(a,4(1pe12.4),a,l2)') 'POR: Gamma_c, tau_star, y_c, N_tau =', &
                  s% x_ctrl(1:4), '   self-consistent search =', s% x_logical_ctrl(1)
               if (s% x_ctrl(1) <= 0d0 .or. s% x_ctrl(2) < 0d0 .or. s% x_ctrl(3) <= 0d0 &
                     .or. s% x_ctrl(4) < 0d0) then
                  write(*,'(a)') 'POR ERROR: set x_ctrl(1) = Gamma_c > 0, ' // &
                     'x_ctrl(2) = tau_star >= 0, x_ctrl(3) = y_c > 0 and ' // &
                     'x_ctrl(4) = N_tau >= 0 in inlist_project'
                  ierr = -1
                  return
               end if
               if (s% use_other_opacity_factor) then
                  write(*,'(a)') 'POR ERROR: use_other_opacity_factor must be .false. ' // &
                     '(the reduction acts inside the convection call only)'
                  ierr = -1
                  return
               end if
               ! The table of the remembered factor goes into the photos. Without
               ! memory there is no table and the photos are MESA's own.
               if (s% x_ctrl(4) > 0d0) then
                  s% other_photo_write => por_photo_write
                  s% other_photo_read => por_photo_read
               end if
            end if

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
            call por_setup_arrays(s)
         end subroutine extras_startup


         integer function extras_start_step(id)
            integer, intent(in) :: id
            integer :: ierr
            type (star_info), pointer :: s
            ierr = 0
            call star_ptr(id, s, ierr)
            if (ierr /= 0) return
            extras_start_step = 0
            call por_setup_arrays(s)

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
            ! --- porosity-reduction project: stop when Si burning is well underway
            if (s% log_center_temperature > 9.6d0) then
               extras_check_model = terminate
               s% termination_code = t_extras_check_model
               write(*, *) 'terminate: logT_center > 9.6 (Si burning well underway)'
               return
            end if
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
            how_many_extra_history_columns = 9
         end function how_many_extra_history_columns


         subroutine data_for_extra_history_columns(id, n, names, vals, ierr)
            integer, intent(in) :: id, n
            character (len=maxlen_history_column_name) :: names(n)
            real(dp) :: vals(n)
            integer, intent(out) :: ierr
            type (star_info), pointer :: s
            integer :: nz
            ierr = 0
            call star_ptr(id, s, ierr)
            if (ierr /= 0) return

            ! note: do NOT add the extras names to history_columns.list
            ! the history_columns.list is only for the built-in history column options.
            ! it must not include the new column names you are adding here.

            ! POR, from the hook's last evaluation of each face
            nz = min(s% nz, size(por_f))
            names(1) = 'por_min_f'          ! smallest factor in the star
            vals(1) = minval(por_f(1:nz))
            names(2) = 'por_mass_reduced'   ! mass at faces with factor below 0.99 (Msun)
            vals(2) = sum(s% dm_bar(1:nz), mask = por_f(1:nz) < 0.99d0)/Msun
            names(3) = 'por_max_Gamma0'     ! largest Eddington ratio before the reduction
            vals(3) = maxval(por_Gamma0(1:nz))
            names(4) = 'por_max_Gamma_after'   ! largest Eddington ratio of the returned result
            vals(4) = maxval(por_Gamma_after(1:nz))
            names(5) = 'por_n_searched'     ! faces where the search ran
            vals(5) = count(por_iters(1:nz) /= 0)
            names(6) = 'por_max_search_iters'   ! most convection calls inside one search
            vals(6) = maxval(abs(por_iters(1:nz)))
            names(7) = 'por_n_not_converged'    ! searches that ended above the tolerance
            vals(7) = count(por_iters(1:nz) < 0)
            names(8) = 'por_max_lag'        ! largest |applied factor - law(Gamma_after/factor)|:
                                            ! the lag behind the law with memory, the
                                            ! leftover of the search without
            vals(8) = maxval(abs(por_lag(1:nz)))
            names(9) = 'por_min_dhdf'       ! smallest slope of the search function at a solution
            vals(9) = minval(por_dhdf(1:nz))

         end subroutine data_for_extra_history_columns


         integer function how_many_extra_profile_columns(id)
            integer, intent(in) :: id
            integer :: ierr
            type (star_info), pointer :: s
            ierr = 0
            call star_ptr(id, s, ierr)
            if (ierr /= 0) return
            how_many_extra_profile_columns = 9
         end function how_many_extra_profile_columns


         subroutine data_for_extra_profile_columns(id, n, nz, names, vals, ierr)
            integer, intent(in) :: id, n, nz
            character (len=maxlen_profile_column_name) :: names(n)
            real(dp) :: vals(nz,n)
            integer, intent(out) :: ierr
            type (star_info), pointer :: s
            integer :: k, nk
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

            ! POR, from the hook's last evaluation of each face
            nk = min(nz, size(por_f))
            names(2) = 'por_f'        ! factor applied at the face (1 where inactive)
            vals(:,2) = 1d0
            vals(1:nk,2) = por_f(1:nk)
            names(3) = 'por_Gamma0'   ! Eddington ratio before the reduction
            vals(:,3) = 0d0
            vals(1:nk,3) = por_Gamma0(1:nk)
            names(4) = 'por_Gamma_after'   ! Eddington ratio of the returned result
            vals(:,4) = 0d0
            vals(1:nk,4) = por_Gamma_after(1:nk)
            names(5) = 'por_f_closed'      ! the closed-form factor law(Gamma0), for comparison
            vals(:,5) = 1d0
            vals(1:nk,5) = por_f_closed(1:nk)
            names(6) = 'por_s'             ! gate*thick (0 where not evaluated: factor 1, nothing remembered)
            vals(:,6) = 0d0
            vals(1:nk,6) = por_s(1:nk)
            names(7) = 'por_lag'           ! applied factor - law(Gamma_after/factor)
            vals(:,7) = 0d0
            vals(1:nk,7) = por_lag(1:nk)
            names(8) = 'por_search_iters'  ! convection calls in the search (0: none, < 0: tolerance not reached)
            vals(:,8) = 0d0
            vals(1:nk,8) = por_iters(1:nk)
            names(9) = 'por_dhdf'          ! slope of the search function at the solution (1 where no search)
            vals(:,9) = 1d0
            vals(1:nk,9) = por_dhdf(1:nk)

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

            ! POR with memory: remember the factor this step ended with
            if (s% use_other_mlt_results .and. s% x_ctrl(4) > 0d0) call por_store_table(s)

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
