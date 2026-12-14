      ! ---- binary writer state (binary_state.inc) ----
      integer :: bin_h_unit = -1
      integer :: bin_p_unit = -1
      logical :: bin_h_initialized = .false.
      logical :: bin_p_initialized = .false.
      integer :: bin_h_ncols = 0
      integer :: bin_p_ncols = 0
      integer :: bin_h_nburn = 0
      integer :: bin_h_nmix = 0
      integer :: bin_h_meta = 0
      integer :: bin_p_meta = 0
      integer(kind=8) :: bin_h_rows = 0
      integer(kind=8) :: bin_p_rows = 0
      integer :: bin_next_profile_num = 1
      type(star_info), pointer :: bin_s => null()
      character(len=64), allocatable :: bin_h_names(:)
      character(len=64), allocatable :: bin_p_names(:)
      character(len=64), allocatable :: bin_h_meta_names(:)
      character(len=64), allocatable :: bin_h_meta_vals(:)
      character(len=64), allocatable :: bin_p_meta_names(:)
      character(len=64), allocatable :: bin_p_meta_vals(:)
      real(dp), parameter :: bin_secyer = 365.25d0*86400d0
      real(dp), parameter :: bin_Msun_g = 1.98892d33
      real(dp), parameter :: bin_Rsun_cm = 6.957d10
      real(dp), parameter :: bin_Lsun = 3.828d33
      real(dp), parameter :: bin_log10e = 0.4342944819032518d0
      real(dp), parameter :: bin_pi = 3.141592653589793d0
      real(dp), parameter :: bin_sigma_sb = 5.670374419d-5
      real(dp), parameter :: bin_cgrav = 6.67430d-8
