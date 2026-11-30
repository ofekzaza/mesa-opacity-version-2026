! ============================================================================
! binary_values.inc — column -> value dispatch tables for binary output
! ============================================================================

! ---------------------------------------------------------------------------
      integer function bin_species_idx(s, cname)
         type(star_info), pointer :: s
         character(len=*), intent(in) :: cname
         integer :: id
         bin_species_idx = 0
         id = chem_get_iso_id(cname)
         if (id > 0) then
            if (id <= size(s% net_iso)) bin_species_idx = s% net_iso(id)
         end if
      end function bin_species_idx

! ---------------------------------------------------------------------------
      real(dp) function bin_center_abundance(s, cname)
         type(star_info), pointer :: s
         character(len=*), intent(in) :: cname
         integer :: idx
         idx = bin_species_idx(s, cname)
         if (idx > 0 .and. idx <= s% species) then
            bin_center_abundance = s% xa(idx, s% nz)
         else
            bin_center_abundance = -99d0
         end if
      end function bin_center_abundance

! ---------------------------------------------------------------------------
      real(dp) function bin_surface_abundance(s, cname)
         type(star_info), pointer :: s
         character(len=*), intent(in) :: cname
         integer :: idx
         idx = bin_species_idx(s, cname)
         if (idx > 0 .and. idx <= s% species) then
            bin_surface_abundance = s% xa(idx, 1)
         else
            bin_surface_abundance = -99d0
         end if
      end function bin_surface_abundance

! ---------------------------------------------------------------------------
      real(dp) function bin_total_mass_species(s, cname)
         type(star_info), pointer :: s
         character(len=*), intent(in) :: cname
         integer :: idx, k
         real(dp) :: sum
         idx = bin_species_idx(s, cname)
         sum = 0d0
         if (idx > 0 .and. idx <= s% species) then
            do k = 1, s% nz
               sum = sum + s% xa(idx, k) * s% dm(k)
            end do
            bin_total_mass_species = sum / bin_Msun_g
         else
            bin_total_mass_species = -99d0
         end if
      end function bin_total_mass_species

! ---------------------------------------------------------------------------
! category index by name (chem_def reaction categories)
! ---------------------------------------------------------------------------
      integer function bin_cat_idx(cname)
         character(len=*), intent(in) :: cname
         select case (trim(cname))
         case ('pp'); bin_cat_idx = 1
         case ('cno'); bin_cat_idx = 2
         case ('tri_alpha'); bin_cat_idx = 3
         case ('c_alpha'); bin_cat_idx = 4
         case ('n_alpha'); bin_cat_idx = 5
         case ('o_alpha'); bin_cat_idx = 6
         case ('ne_alpha'); bin_cat_idx = 7
         case ('na_alpha'); bin_cat_idx = 8
         case ('mg_alpha'); bin_cat_idx = 9
         case ('si_alpha'); bin_cat_idx = 10
         case ('s_alpha'); bin_cat_idx = 11
         case ('ar_alpha'); bin_cat_idx = 12
         case ('ca_alpha'); bin_cat_idx = 13
         case ('ti_alpha'); bin_cat_idx = 14
         case ('cr_alpha'); bin_cat_idx = 15
         case ('fe_co_ni'); bin_cat_idx = 16
         case ('c12_c12'); bin_cat_idx = 17
         case ('c12_o16'); bin_cat_idx = 18
         case ('o16_o16'); bin_cat_idx = 19
         case ('pnhe4'); bin_cat_idx = 20
         case ('photo'); bin_cat_idx = 21
         case ('ni56_co56'); bin_cat_idx = 22
         case ('co56_fe56'); bin_cat_idx = 23
         case ('other'); bin_cat_idx = 24
         case default; bin_cat_idx = 0
         end select
      end function bin_cat_idx

! ---------------------------------------------------------------------------
      subroutine bin_add_all_categories(names, n)
         character(len=64), intent(inout) :: names(:)
         integer, intent(inout) :: n
         integer :: i, j
         character(len=64) :: cat(24)
         logical :: present
         cat(1) = 'pp'; cat(2) = 'cno'; cat(3) = 'tri_alpha'
         cat(4) = 'c_alpha'; cat(5) = 'n_alpha'; cat(6) = 'o_alpha'
         cat(7) = 'ne_alpha'; cat(8) = 'na_alpha'; cat(9) = 'mg_alpha'
         cat(10) = 'si_alpha'; cat(11) = 's_alpha'; cat(12) = 'ar_alpha'
         cat(13) = 'ca_alpha'; cat(14) = 'ti_alpha'; cat(15) = 'cr_alpha'
         cat(16) = 'fe_co_ni'; cat(17) = 'c12_c12'; cat(18) = 'c12_o16'
         cat(19) = 'o16_o16'; cat(20) = 'pnhe4'; cat(21) = 'photo'
         cat(22) = 'ni56_co56'; cat(23) = 'co56_fe56'; cat(24) = 'other'
         do i = 1, 24
            present = .false.
            do j = 1, n
               if (trim(names(j)) == trim(cat(i))) then
                  present = .true.
                  exit
               end if
            end do
            if (.not. present .and. n < size(names)) then
               n = n + 1
               names(n) = trim(cat(i))
            end if
         end do
      end subroutine bin_add_all_categories

! ---------------------------------------------------------------------------
! region machinery (ported from star/private/history.f90)
! ---------------------------------------------------------------------------
      subroutine bin_count_regions(mx_type, cnt, min_ktop, min_kbot, nz)
         integer, intent(in) :: mx_type(:), nz
         integer, intent(out) :: cnt, min_ktop, min_kbot
         integer :: k, kbot, cur_type
         real(dp) :: prev_qtop, qtop, dq, min_dq
         cnt = 1
         min_ktop = 1
         min_kbot = nz
         prev_qtop = 0d0
         min_dq = 1d0
         kbot = nz
         cur_type = mx_type(nz)
         do k = nz - 1, 1, -1
            if (cur_type == mx_type(k)) cycle
            qtop = bin_s% q(k + 1)
            dq = qtop - prev_qtop
            if (dq < min_dq) then
               min_dq = dq; min_ktop = k + 1; min_kbot = kbot
            end if
            kbot = k
            cnt = cnt + 1
            cur_type = mx_type(k)
            prev_qtop = qtop
         end do
         qtop = 1d0
         dq = qtop - prev_qtop
         if (dq < min_dq) then
            min_dq = dq; min_ktop = 1; min_kbot = kbot
         end if
      end subroutine bin_count_regions

      subroutine bin_remove_region(mx_type, min_ktop, min_kbot, nz)
         integer, intent(inout) :: mx_type(:)
         integer, intent(in) :: min_ktop, min_kbot, nz
         integer :: new_type
         if (min_ktop > 1) then
            new_type = mx_type(min_ktop - 1)
         else if (min_kbot < nz) then
            new_type = mx_type(min_kbot + 1)
         else
            return
         end if
         mx_type(min_ktop:min_kbot) = new_type
      end subroutine bin_remove_region

      subroutine bin_set_mix_types(mx_type, mx_regions, nz)
         integer, intent(inout) :: mx_type(:)
         integer, intent(in) :: mx_regions, nz
         integer :: cnt, min_ktop, min_kbot, imax, i, prev_cnt, k
         do k = 1, nz
            mx_type(k) = bin_s% mixing_type(k)
         end do
         imax = nz
         do i = 1, imax
            call bin_count_regions(mx_type, cnt, min_ktop, min_kbot, nz)
            if (cnt <= mx_regions) exit
            if (i > 1 .and. cnt >= prev_cnt) return
            prev_cnt = cnt
            call bin_remove_region(mx_type, min_ktop, min_kbot, nz)
         end do
      end subroutine bin_set_mix_types

      subroutine bin_find_weakest(mx_type, nz, dmax_out, min_ktop, min_kbot)
         integer, intent(in) :: mx_type(:), nz
         real(dp), intent(out) :: dmax_out
         integer, intent(out) :: min_ktop, min_kbot
         integer :: k, kbot, cur_type
         real(dp) :: D_max
         min_ktop = 1
         min_kbot = nz
         dmax_out = 1d99
         kbot = nz
         cur_type = mx_type(nz)
         do k = nz - 1, 1, -1
            if (cur_type == mx_type(k)) cycle
            if (cur_type /= no_mixing .and. &
                cur_type /= thermohaline_mixing .and. &
                cur_type /= semiconvective_mixing) then
               D_max = maxval(bin_s% D_mix_non_rotation(k + 1:kbot))
               if (D_max < dmax_out) then
                  dmax_out = D_max; min_ktop = k + 1; min_kbot = kbot
               end if
            end if
            kbot = k
            cur_type = mx_type(k)
         end do
         if (cur_type == no_mixing) then
            D_max = maxval(bin_s% D_mix_non_rotation(1:kbot))
            if (D_max < dmax_out) then
               dmax_out = D_max; min_ktop = 1; min_kbot = kbot
            end if
         end if
      end subroutine bin_find_weakest

      subroutine bin_prune_weak_mixing_regions(mx_type, mx_regions, nz)
         integer, intent(inout) :: mx_type(:)
         integer, intent(in) :: mx_regions, nz
         integer :: i, min_ktop, min_kbot
         real(dp) :: D_max
         do i = 1, 1000
            call bin_find_weakest(mx_type, nz, D_max, min_ktop, min_kbot)
            if (D_max > bin_s% mixing_D_limit_for_log) return
            if (mx_type(min_ktop) == no_mixing) return
            mx_type(min_ktop:min_kbot) = no_mixing
         end do
      end subroutine bin_prune_weak_mixing_regions

      subroutine bin_set_burn_types(b_type, b_regions, nz)
         integer, intent(inout) :: b_type(:)
         integer, intent(in) :: b_regions, nz
         integer :: cnt, min_ktop, min_kbot, imax, i, prev_cnt, k
         real(dp) :: val
         do k = 1, nz
            val = bin_s% eps_nuc(k) - bin_s% non_nuc_neu(k)
            b_type(k) = int(sign(1d0, val) * max(0d0, 1d0 + bin_safe_log10(abs(val))))
         end do
         imax = nz
         do i = 1, imax
            call bin_count_regions(b_type, cnt, min_ktop, min_kbot, nz)
            if (cnt <= b_regions) return
            if (i > 1 .and. cnt >= prev_cnt) return
            prev_cnt = cnt
            call bin_remove_region(b_type, min_ktop, min_kbot, nz)
         end do
      end subroutine bin_set_burn_types

      integer function bin_region_top(mx_type, j, nz)
         integer, intent(in) :: mx_type(:), j, nz
         integer :: k, cnt, cur_type
         cnt = 1
         cur_type = mx_type(nz)
         do k = nz - 1, 1, -1
            if (cur_type == mx_type(k)) cycle
            if (cnt == j) then
               bin_region_top = k + 1
               return
            end if
            cnt = cnt + 1
            cur_type = mx_type(k)
         end do
         if (cnt == j) then
            bin_region_top = 1
         else
            bin_region_top = -1
         end if
      end function bin_region_top

      real(dp) function bin_interp_burn_q(k, nz)
         integer, intent(in) :: k, nz
         real(dp) :: eps, eps0, eps1, d0, d1, q0, q1
         type(star_info), pointer :: s
         s => bin_s
         if (k <= 0) then
            bin_interp_burn_q = -1d0
            return
         end if
         bin_interp_burn_q = s% q(k)
         if (k == 1) return
         eps1 = s% eps_nuc(k) - s% non_nuc_neu(k)
         eps0 = s% eps_nuc(k - 1) - s% non_nuc_neu(k - 1)
         d1 = sign(1d0, eps1) * log10(max(1d0, abs(eps1)))
         d0 = sign(1d0, eps0) * log10(max(1d0, abs(eps0)))
         eps = 10d0 ** max(d0, d1)
         d0 = eps0 - eps
         d1 = eps1 - eps
         if (d0 * d1 >= 0d0) return
         q1 = s% q(k) - s% dq(k) * 0.5d0
         q0 = s% q(k - 1) - s% dq(k - 1) * 0.5d0
         if (d0 == d1) return
         bin_interp_burn_q = (q1 * d0 - q0 * d1) / (d0 - d1)
      end function bin_interp_burn_q

! ---------------------------------------------------------------------------
      subroutine bin_largest_mix_locs(s, cname, v)
         type(star_info), pointer :: s
         character(len=*), intent(in) :: cname
         real(dp), intent(out) :: v
         integer :: nz, k, ktop, kbot, cur_type, nr, i
         integer, allocatable :: rtop(:), rbot(:), rtype(:)
         real(dp), allocatable :: widths(:)
         real(dp) :: width
         logical :: conv_only
         v = -99d0
         nz = s% nz
         conv_only = (cname(1:4) == 'conv')
         allocate(rtop(nz), rbot(nz), rtype(nz), widths(nz))
         nr = 0
         kbot = nz
         cur_type = s% mixing_type(nz)
         do k = nz - 1, 1, -1
            if (cur_type == s% mixing_type(k)) cycle
            nr = nr + 1
            rtop(nr) = k + 1
            rbot(nr) = kbot
            rtype(nr) = cur_type
            kbot = k
            cur_type = s% mixing_type(k)
         end do
         nr = nr + 1
         rtop(nr) = 1
         rbot(nr) = kbot
         rtype(nr) = cur_type
         do i = 1, nr
            if (conv_only .and. rtype(i) /= convective_mixing) then
               widths(i) = -1d0
            else if (.not. conv_only .and. rtype(i) == no_mixing) then
               widths(i) = -1d0
            else
               widths(i) = s% q(rtop(i)) - s% q(rbot(i))
            end if
         end do
         if (index(cname, 'mx2') > 0) then
            call bin_pick_largest(widths, rtop, rbot, nr, 2, ktop, kbot, width)
         else
            call bin_pick_largest(widths, rtop, rbot, nr, 1, ktop, kbot, width)
         end if
         if (width <= 0d0) then
            v = 0d0
            deallocate(rtop, rbot, rtype, widths)
            return
         end if
         if (index(cname, '_top') > 0) then
            v = s% q(ktop)
         else
            v = s% q(kbot)
         end if
         deallocate(rtop, rbot, rtype, widths)
      end subroutine bin_largest_mix_locs

      subroutine bin_pick_largest(widths, rtop, rbot, nr, which, ktop, kbot, width)
         real(dp), intent(in) :: widths(:)
         integer, intent(in) :: rtop(:), rbot(:), nr, which
         integer, intent(out) :: ktop, kbot
         real(dp), intent(out) :: width
         integer :: i, c1, c2, nz
         real(dp) :: w1, w2
         nz = size(rtop)
         w1 = -1d0
         w2 = -1d0
         c1 = 0
         c2 = 0
         do i = 1, nr
            if (widths(i) > w1) then
               w2 = w1; c2 = c1
               w1 = widths(i); c1 = i
            else if (widths(i) > w2) then
               w2 = widths(i); c2 = i
            end if
         end do
         if (which == 2) then
            if (c2 == 0) then
               ktop = 1; kbot = nz; width = -1d0
            else
               ktop = rtop(c2); kbot = rbot(c2); width = w2
            end if
         else
            if (c1 == 0) then
               ktop = 1; kbot = nz; width = -1d0
            else
               ktop = rtop(c1); kbot = rbot(c1); width = w1
            end if
         end if
      end subroutine bin_pick_largest

! ---------------------------------------------------------------------------
! history value dispatch
! ---------------------------------------------------------------------------
      subroutine bin_history_row(s, vals)
         type(star_info), pointer :: s
         real(dp), intent(out) :: vals(:)
         integer :: c, nz, i, j, k, idx
         real(dp) :: v, r_sun, m_cgs, g_surf
         integer, allocatable :: b_type(:), m_type(:)
         bin_s => s
         nz = s% nz
         allocate(b_type(nz), m_type(nz))
         call bin_set_burn_types(b_type, bin_h_nburn, nz)
         call bin_set_mix_types(m_type, bin_h_nmix, nz)
         call bin_prune_weak_mixing_regions(m_type, bin_h_nmix, nz)
         do c = 1, bin_h_ncols
            v = -99d0
            select case (trim(bin_h_names(c)))
            case ('model_number')
               v = dble(s% model_number)
            case ('num_zones')
               v = dble(s% nz)
            case ('star_age')
               v = s% star_age
            case ('star_age_sec')
               v = s% star_age * bin_secyer
            case ('star_age_min')
               v = s% star_age * bin_secyer / 60d0
            case ('star_age_hr')
               v = s% star_age * bin_secyer / 3600d0
            case ('star_age_day')
               v = s% star_age * bin_secyer / 86400d0
            case ('time_step')
               v = s% time_step
            case ('time_step_sec')
               v = s% dt
            case ('time_step_days')
               v = s% dt / 86400d0
            case ('log_dt')
               v = bin_safe_log10(s% time_step)
            case ('log_dt_sec')
               v = bin_safe_log10(s% dt)
            case ('log_dt_days')
               v = bin_safe_log10(s% dt / 86400d0)
            case ('star_mass')
               v = s% star_mass
            case ('log_xmstar')
               v = bin_safe_log10(s% xmstar)
            case ('log_abs_mdot')
               v = bin_safe_log10(abs(s% star_mdot))
            case ('mass_conv_core')
               v = s% mass_conv_core
            case ('he_core_mass')
               v = s% he_core_mass
            case ('co_core_mass')
               v = s% co_core_mass
            case ('one_core_mass')
               v = s% one_core_mass
            case ('fe_core_mass')
               v = s% fe_core_mass
            case ('neutron_rich_core_mass')
               v = s% neutron_rich_core_mass
            case ('kh_timescale')
               v = s% kh_timescale
            case ('effective_T')
               v = s% Teff
            case ('log_Teff')
               v = bin_safe_log10(s% Teff)
            case ('luminosity')
               v = s% photosphere_L
            case ('log_L')
               v = bin_safe_log10(s% photosphere_L)
            case ('log_R')
               v = bin_safe_log10(s% r(1)) - log10(bin_Rsun_cm)
            case ('log_g')
               r_sun = s% r(1) / bin_Rsun_cm
               m_cgs = s% star_mass * bin_Msun_g
               g_surf = bin_cgrav * m_cgs / (r_sun * bin_Rsun_cm)**2
               v = bin_safe_log10(g_surf)
            case ('v_surf_km_s')
               v = s% v_surf / 1d5
            case ('surf_avg_j_rot')
               v = s% j_rot_avg_surf
            case ('surf_avg_omega')
               v = s% omega_avg_surf
            case ('surf_avg_omega_crit')
               v = s% omega_crit_avg_surf
            case ('surf_avg_omega_div_omega_crit')
               v = s% w_div_w_crit_avg_surf
            case ('surf_avg_v_rot')
               v = s% v_rot_avg_surf * 1d-5
            case ('surf_avg_v_crit')
               v = s% v_crit_avg_surf * 1d-5
            case ('surf_avg_v_div_v_crit')
               v = s% v_div_v_crit_avg_surf
            case ('surf_avg_Lrad_div_Ledd')
               v = s% Lrad_div_Ledd_avg_surf
            case ('log_LH')
               v = bin_safe_log10(s% power_h_burn)
            case ('log_LHe')
               v = bin_safe_log10(s% power_he_burn)
            case ('log_LZ')
               v = bin_safe_log10(s% power_z_burn)
            case ('log_Lnuc')
               v = bin_safe_log10(s% power_nuc_burn)
            case ('log_Lneu')
               v = bin_safe_log10(s% power_neutrinos)
            case ('log_Lneu_nuc')
               v = bin_safe_log10(s% power_nuc_neutrinos)
            case ('log_Lneu_nonnuc')
               v = bin_safe_log10(s% power_nonnuc_neutrinos)
            case ('log_Lphoto')
               v = bin_safe_log10(s% power_photo)
            case ('pp')
               v = bin_history_cat_power(s, 1)
            case ('cno')
               v = bin_history_cat_power(s, 2)
            case ('tri_alpha')
               v = bin_history_cat_power(s, 3)
            case ('log_center_T', 'log_cntr_T')
               v = s% log_center_temperature
            case ('log_center_Rho', 'log_cntr_Rho')
               v = s% log_center_density
            case ('log_cntr_P')
               v = s% log_center_pressure
            case ('center_T')
               v = 10d0 ** s% log_center_temperature
            case ('center_Rho')
               v = 10d0 ** s% log_center_density
            case ('center_mu')
               v = s% center_mu
            case ('center_ye')
               v = s% center_ye
            case ('center_abar')
               v = s% center_abar
            case ('log_center_eps_nuc')
               v = bin_safe_log10(s% center_eps_nuc)
            case ('center_entropy')
               v = s% center_entropy
            case ('center_omega')
               v = s% center_omega
            case ('center_omega_div_omega_crit')
               v = s% center_omega_div_omega_crit
            case ('log_max_T')
               v = bin_safe_log10(maxval(s% T(1:nz)))
            case ('gamma1_min')
               v = minval(s% gamma1(1:nz))
            case ('phase_of_evolution')
               v = dble(s% phase_of_evolution)
            case ('num_retries')
               v = dble(s% num_retries)
            case ('num_solver_iterations')
               v = dble(s% num_solver_iterations)
            case ('total_energy')
               v = s% total_energy
            case ('log_total_energy')
               v = bin_safe_log10(abs(s% total_energy))
            case ('total_energy_foe')
               v = s% total_energy / 1d51
            case ('log_total_angular_momentum')
               v = bin_safe_log10(abs(s% total_angular_momentum))
            case ('epsnuc_M_1')
               v = s% burn_zone_mass(1, 1)
            case ('epsnuc_M_2')
               v = s% burn_zone_mass(2, 1)
            case ('epsnuc_M_3')
               v = s% burn_zone_mass(3, 1)
            case ('epsnuc_M_4')
               v = s% burn_zone_mass(4, 1)
            case ('epsnuc_M_5')
               v = s% burn_zone_mass(1, 2)
            case ('epsnuc_M_6')
               v = s% burn_zone_mass(2, 2)
            case ('epsnuc_M_7')
               v = s% burn_zone_mass(3, 2)
            case ('epsnuc_M_8')
               v = s% burn_zone_mass(4, 2)
            case ('conv_mx1_top', 'conv_mx1_bot', 'conv_mx2_top', 'conv_mx2_bot', &
                  'mx1_top', 'mx1_bot', 'mx2_top', 'mx2_bot')
               call bin_largest_mix_locs(s, trim(bin_h_names(c)), v)
            case default
               call bin_history_generic(s, trim(bin_h_names(c)), b_type, m_type, nz, v)
            end select
            vals(c) = v
         end do
         deallocate(b_type, m_type)
      end subroutine bin_history_row

! ---------------------------------------------------------------------------
      real(dp) function bin_history_cat_power(s, icat)
         type(star_info), pointer :: s
         integer, intent(in) :: icat
         real(dp) :: sum
         integer :: k
         sum = 0d0
         if (associated(s% eps_nuc_categories)) then
            if (icat <= size(s% eps_nuc_categories, 1)) then
               do k = 1, s% nz
                  sum = sum + s% eps_nuc_categories(icat, k) * s% dm(k)
               end do
            end if
         end if
         bin_history_cat_power = sum / bin_Lsun
      end function bin_history_cat_power

! ---------------------------------------------------------------------------
      subroutine bin_history_generic(s, cname, b_type, m_type, nz, v)
         type(star_info), pointer :: s
         character(len=*), intent(in) :: cname
         integer, intent(in) :: b_type(:), m_type(:), nz
         real(dp), intent(out) :: v
         integer :: k, idx, ii
         v = -99d0
         if (index(cname, 'center_') == 1 .and. len_trim(cname) > 7) then
            v = bin_center_abundance(s, cname(8:))
            return
         end if
         if (index(cname, 'surface_') == 1 .and. len_trim(cname) > 8) then
            v = bin_surface_abundance(s, cname(9:))
            return
         end if
         if (index(cname, 'total_mass_') == 1 .and. len_trim(cname) > 12) then
            v = bin_total_mass_species(s, cname(13:))
            return
         end if
         if (index(cname, 'burn_') == 1 .and. len_trim(cname) > 9) then
            read(cname(10:), *, iostat=idx) ii
            if (index(cname, 'burn_type_') == 1) then
               k = bin_region_top(b_type, ii, nz)
               if (k > 0) v = dble(b_type(k))
            else if (index(cname, 'burn_qtop_') == 1) then
               v = bin_interp_burn_q(bin_region_top(b_type, ii, nz), nz)
            end if
            return
         end if
         if (index(cname, 'mix_') == 1 .and. len_trim(cname) > 8) then
            read(cname(9:), *, iostat=idx) ii
            if (index(cname, 'mix_type_') == 1) then
               k = bin_region_top(m_type, ii, nz)
               if (k > 0) v = dble(m_type(k))
            else if (index(cname, 'mix_qtop_') == 1) then
               k = bin_region_top(m_type, ii, nz)
               if (k <= 1) then
                  v = 1d0
               else
                  v = s% q(k - 1) - s% cz_bdy_dq(k - 1)
               end if
            end if
         end if
      end subroutine bin_history_generic

! ---------------------------------------------------------------------------
! profile value dispatch
! ---------------------------------------------------------------------------
      subroutine bin_profile_row(s, k, vals)
         type(star_info), pointer :: s
         integer, intent(in) :: k
         real(dp), intent(out) :: vals(:)
         integer :: c, idx, nz
         real(dp) :: r_inner, g_acc, vesc2
         bin_s => s
         nz = s% nz
         do c = 1, bin_p_ncols
            vals(c) = -99d0
            select case (trim(bin_p_names(c)))
            case ('zone')
               vals(c) = dble(k)
            case ('mass')
               vals(c) = s% m(k) / bin_Msun_g
            case ('mmid')
               vals(c) = 0.5d0 * (s% m(k) + s% m(min(k + 1, nz))) / bin_Msun_g
            case ('q')
               vals(c) = s% q(k)
            case ('logdq')
               vals(c) = bin_safe_log10(s% dq(k))
            case ('dm')
               vals(c) = s% dm(k)
            case ('logR')
               vals(c) = bin_safe_log10(s% r(k)) - log10(bin_Rsun_cm)
            case ('logT')
               vals(c) = s% lnT(k) * bin_log10e
            case ('logRho')
               vals(c) = s% lnd(k) * bin_log10e
            case ('logP')
               vals(c) = s% lnPeos(k) * bin_log10e
            case ('logPgas')
               vals(c) = s% lnPgas(k) * bin_log10e
            case ('temperature')
               vals(c) = s% T(k)
            case ('rho')
               vals(c) = s% rho(k)
            case ('pressure')
               vals(c) = s% Peos(k)
            case ('prad')
               vals(c) = s% Prad(k)
            case ('pgas')
               vals(c) = s% Pgas(k)
            case ('pgas_div_ptotal')
               vals(c) = s% Pgas(k) / s% Peos(k)
            case ('x_mass_fraction_H', 'x')
               vals(c) = s% X(k)
            case ('y_mass_fraction_He', 'y')
               vals(c) = s% Y(k)
            case ('z_mass_fraction_metals', 'z')
               vals(c) = s% Z(k)
            case ('log_z')
               vals(c) = bin_safe_log10(s% Z(k))
            case ('extra_opacity_factor')
               vals(c) = s% extra_opacity_factor(k)
            case ('energy')
               vals(c) = s% energy(k)
            case ('logE')
               vals(c) = s% lnE(k) * bin_log10e
            case ('entropy')
               vals(c) = s% entropy(k)
            case ('eta')
               vals(c) = s% eta(k)
            case ('mu')
               vals(c) = s% mu(k)
            case ('grada')
               vals(c) = s% grada(k)
            case ('gamma1')
               vals(c) = s% gamma1(k)
            case ('free_e')
               vals(c) = exp(s% lnfree_e(k))
            case ('csound')
               vals(c) = s% csound(k)
            case ('abar')
               vals(c) = s% abar(k)
            case ('zbar')
               vals(c) = s% zbar(k)
            case ('z2bar')
               vals(c) = s% z2bar(k)
            case ('ye')
               vals(c) = s% ye(k)
            case ('log_opacity')
               vals(c) = bin_safe_log10(s% opacity(k))
            case ('luminosity', 'lum_erg_s')
               vals(c) = s% L(k) / bin_Lsun
            case ('logL')
               vals(c) = bin_safe_log10(s% L(k) / bin_Lsun)
            case ('conv_vel')
               vals(c) = s% conv_vel(k)
            case ('gradT')
               vals(c) = s% gradT(k)
            case ('gradr')
               vals(c) = s% gradr(k)
            case ('gradT_sub_grada')
               vals(c) = s% gradT(k) - s% grada(k)
            case ('mix_type')
               vals(c) = dble(s% mixing_type(k))
            case ('tau')
               vals(c) = s% tau(k)
            case ('logtau')
               vals(c) = bin_safe_log10(s% tau(k))
            case ('vel_km_per_s')
               if (associated(s% v)) vals(c) = s% v(k) / 1d5
            case ('velocity')
               if (associated(s% v)) vals(c) = s% v(k)
            case ('v_div_r')
               if (associated(s% v)) vals(c) = s% v(k) / s% r(k)
            case ('v_div_csound')
               if (associated(s% v)) vals(c) = s% v(k) / s% csound(k)
            case ('v_div_v_escape')
               if (associated(s% v)) then
                  g_acc = bin_cgrav * s% m(k) / s% r(k)**2
                  vesc2 = 2d0 * g_acc * s% r(k)
                  if (vesc2 > 0d0) vals(c) = s% v(k) / sqrt(vesc2)
               end if
            case ('radius')
               vals(c) = s% r(k) / bin_Rsun_cm
            case ('radius_cm')
               vals(c) = s% r(k)
            case ('logR_cm')
               vals(c) = bin_safe_log10(s% r(k))
            case ('rmid')
               vals(c) = s% rmid(k) / bin_Rsun_cm
            case ('dr')
               if (k < nz) then
                  vals(c) = s% r(k) - s% r(k + 1)
               else
                  vals(c) = s% r(k)
               end if
            case ('log_dr')
               if (k < nz) then
                  vals(c) = bin_safe_log10(s% r(k) - s% r(k + 1))
               else
                  vals(c) = bin_safe_log10(s% r(k))
               end if
            case ('dr_div_cs')
               if (k < nz) then
                  vals(c) = (s% r(k) - s% r(k + 1)) / s% csound(k)
               else
                  vals(c) = s% r(k) / s% csound(k)
               end if
            case ('log_dr_div_cs')
               if (k < nz) then
                  vals(c) = bin_safe_log10((s% r(k) - s% r(k + 1)) / s% csound(k))
               else
                  vals(c) = bin_safe_log10(s% r(k) / s% csound(k))
               end if
            case ('log_cell_collapse_time')
               if (k < nz) then
                  vals(c) = bin_safe_log10((s% r(k) - s% r(k + 1)) / s% csound(k))
               else
                  vals(c) = bin_safe_log10(s% r(k) / s% csound(k))
               end if
            case ('eps_nuc')
               vals(c) = s% eps_nuc(k)
            case ('eps_grav')
               if (associated(s% eps_grav_ad)) vals(c) = s% eps_grav_ad(k)% val
            case ('non_nuc_neu')
               vals(c) = s% non_nuc_neu(k)
            case ('L_div_Ledd_effective')   ! extra profile column from extras
               vals(c) = s% gradT(k) * 4d0 * (s% T(k)**4) * 7.5646d-15 &
                  / (3d0 * s% Peos(k))
            case default
               idx = bin_species_idx(s, trim(bin_p_names(c)))
               if (idx > 0 .and. idx <= s% species) then
                  vals(c) = s% xa(idx, k)
               else
                  idx = bin_cat_idx(trim(bin_p_names(c)))
                  if (idx > 0 .and. associated(s% eps_nuc_categories)) then
                     if (idx <= size(s% eps_nuc_categories, 1)) then
                        vals(c) = s% eps_nuc_categories(idx, k)
                     end if
                  end if
               end if
            end select
         end do
      end subroutine bin_profile_row
