!> Drop-in LibXC 7.1.2 Fortran 2003 interface module (`xc_f03_lib_m`) for `librustxc`.
!>
!> Compile and link directly against `librustxc.so` (or `librustxc.a`):
!>   gfortran -c fortran/xc_f03_lib_m.f90
!>   gfortran my_code.f90 xc_f03_lib_m.o -Ltarget/release -lrustxc -Wl,-rpath,target/release
module xc_f03_lib_m
  use, intrinsic :: iso_c_binding
  implicit none
  private

  ! Spin constants
  integer(c_int), parameter, public :: XC_UNPOLARIZED = 1
  integer(c_int), parameter, public :: XC_POLARIZED   = 2

  ! Family constants
  integer(c_int), parameter, public :: XC_FAMILY_UNKNOWN  = -1
  integer(c_int), parameter, public :: XC_FAMILY_LDA      = 1
  integer(c_int), parameter, public :: XC_FAMILY_GGA      = 2
  integer(c_int), parameter, public :: XC_FAMILY_MGGA     = 4
  integer(c_int), parameter, public :: XC_FAMILY_HYB_GGA  = 32
  integer(c_int), parameter, public :: XC_FAMILY_HYB_MGGA = 64
  integer(c_int), parameter, public :: XC_FAMILY_HYB_LDA  = 128

  ! Kind constants
  integer(c_int), parameter, public :: XC_EXCHANGE             = 0
  integer(c_int), parameter, public :: XC_CORRELATION          = 1
  integer(c_int), parameter, public :: XC_EXCHANGE_CORRELATION = 2
  integer(c_int), parameter, public :: XC_KINETIC              = 3

  ! Capability flags
  integer(c_int), parameter, public :: XC_FLAGS_HAVE_EXC = 1
  integer(c_int), parameter, public :: XC_FLAGS_HAVE_VXC = 2
  integer(c_int), parameter, public :: XC_FLAGS_HAVE_FXC = 4
  integer(c_int), parameter, public :: XC_FLAGS_HAVE_KXC = 8
  integer(c_int), parameter, public :: XC_FLAGS_HAVE_LXC = 16

  type, public :: xc_f03_func_t
    type(c_ptr) :: ptr = c_null_ptr
  end type xc_f03_func_t

  type, public :: xc_f03_func_info_t
    type(c_ptr) :: ptr = c_null_ptr
  end type xc_f03_func_info_t

  public :: xc_f03_version
  public :: xc_f03_functional_get_number
  public :: xc_f03_number_of_functionals
  public :: xc_f03_available_functional_numbers
  public :: xc_f03_func_init, xc_f03_func_end
  public :: xc_f03_func_get_info
  public :: xc_f03_func_info_get_number, xc_f03_func_info_get_kind
  public :: xc_f03_func_info_get_family, xc_f03_func_info_get_flags
  public :: xc_f03_hyb_exx_coef, xc_f03_hyb_cam_coef, xc_f03_nlc_coef
  public :: xc_f03_func_set_dens_threshold, xc_f03_func_set_ext_params
  public :: xc_f03_func_set_ext_params_name
  public :: xc_f03_lda_exc, xc_f03_lda_vxc, xc_f03_lda_exc_vxc
  public :: xc_f03_lda_fxc, xc_f03_lda_kxc, xc_f03_lda_lxc
  public :: xc_f03_gga_exc, xc_f03_gga_vxc, xc_f03_gga_exc_vxc
  public :: xc_f03_gga_fxc, xc_f03_gga_kxc, xc_f03_gga_lxc
  public :: xc_f03_mgga_exc, xc_f03_mgga_vxc, xc_f03_mgga_exc_vxc
  public :: xc_f03_mgga_fxc, xc_f03_mgga_kxc

  interface
    subroutine c_xc_version(major, minor, micro) bind(c, name="xc_version")
      import :: c_int
      integer(c_int), intent(out) :: major, minor, micro
    end subroutine c_xc_version

    integer(c_int) function c_xc_functional_get_number(name) bind(c, name="xc_functional_get_number")
      import :: c_int, c_char
      character(kind=c_char), intent(in) :: name(*)
    end function c_xc_functional_get_number

    integer(c_int) function c_xc_number_of_functionals() bind(c, name="xc_number_of_functionals")
      import :: c_int
    end function c_xc_number_of_functionals

    subroutine c_xc_available_functional_numbers(list) bind(c, name="xc_available_functional_numbers")
      import :: c_int
      integer(c_int), intent(out) :: list(*)
    end subroutine c_xc_available_functional_numbers

    type(c_ptr) function c_xc_func_alloc() bind(c, name="xc_func_alloc")
      import :: c_ptr
    end function c_xc_func_alloc

    subroutine c_xc_func_free(p) bind(c, name="xc_func_free")
      import :: c_ptr
      type(c_ptr), value :: p
    end subroutine c_xc_func_free

    integer(c_int) function c_xc_func_init(p, functional, nspin) bind(c, name="xc_func_init")
      import :: c_ptr, c_int
      type(c_ptr), value :: p
      integer(c_int), value :: functional, nspin
    end function c_xc_func_init

    subroutine c_xc_func_end(p) bind(c, name="xc_func_end")
      import :: c_ptr
      type(c_ptr), value :: p
    end subroutine c_xc_func_end

    type(c_ptr) function c_xc_func_get_info(p) bind(c, name="xc_func_get_info")
      import :: c_ptr
      type(c_ptr), value :: p
    end function c_xc_func_get_info

    integer(c_int) function c_xc_func_info_get_number(info) bind(c, name="xc_func_info_get_number")
      import :: c_ptr, c_int
      type(c_ptr), value :: info
    end function c_xc_func_info_get_number

    integer(c_int) function c_xc_func_info_get_kind(info) bind(c, name="xc_func_info_get_kind")
      import :: c_ptr, c_int
      type(c_ptr), value :: info
    end function c_xc_func_info_get_kind

    integer(c_int) function c_xc_func_info_get_family(info) bind(c, name="xc_func_info_get_family")
      import :: c_ptr, c_int
      type(c_ptr), value :: info
    end function c_xc_func_info_get_family

    integer(c_int) function c_xc_func_info_get_flags(info) bind(c, name="xc_func_info_get_flags")
      import :: c_ptr, c_int
      type(c_ptr), value :: info
    end function c_xc_func_info_get_flags

    real(c_double) function c_xc_hyb_exx_coef(p) bind(c, name="xc_hyb_exx_coef")
      import :: c_ptr, c_double
      type(c_ptr), value :: p
    end function c_xc_hyb_exx_coef

    subroutine c_xc_hyb_cam_coef(p, omega, alpha, beta) bind(c, name="xc_hyb_cam_coef")
      import :: c_ptr, c_double
      type(c_ptr), value :: p
      real(c_double), intent(out) :: omega, alpha, beta
    end subroutine c_xc_hyb_cam_coef

    subroutine c_xc_nlc_coef(p, nlc_b, nlc_c) bind(c, name="xc_nlc_coef")
      import :: c_ptr, c_double
      type(c_ptr), value :: p
      real(c_double), intent(out) :: nlc_b, nlc_c
    end subroutine c_xc_nlc_coef

    subroutine c_xc_func_set_dens_threshold(p, t_dens) bind(c, name="xc_func_set_dens_threshold")
      import :: c_ptr, c_double
      type(c_ptr), value :: p
      real(c_double), value :: t_dens
    end subroutine c_xc_func_set_dens_threshold

    subroutine c_xc_func_set_ext_params(p, ext_params) bind(c, name="xc_func_set_ext_params")
      import :: c_ptr, c_double
      type(c_ptr), value :: p
      real(c_double), intent(in) :: ext_params(*)
    end subroutine c_xc_func_set_ext_params

    subroutine c_xc_func_set_ext_params_name(p, name, par) bind(c, name="xc_func_set_ext_params_name")
      import :: c_ptr, c_char, c_double
      type(c_ptr), value :: p
      character(kind=c_char), intent(in) :: name(*)
      real(c_double), value :: par
    end subroutine c_xc_func_set_ext_params_name

    subroutine c_xc_lda_exc(p, np, rho, zk) bind(c, name="xc_lda_exc")
      import :: c_ptr, c_size_t, c_double
      type(c_ptr), value :: p
      integer(c_size_t), value :: np
      real(c_double), intent(in) :: rho(*)
      real(c_double), intent(out) :: zk(*)
    end subroutine c_xc_lda_exc

    subroutine c_xc_lda_vxc(p, np, rho, vrho) bind(c, name="xc_lda_vxc")
      import :: c_ptr, c_size_t, c_double
      type(c_ptr), value :: p
      integer(c_size_t), value :: np
      real(c_double), intent(in) :: rho(*)
      real(c_double), intent(out) :: vrho(*)
    end subroutine c_xc_lda_vxc

    subroutine c_xc_lda_exc_vxc(p, np, rho, zk, vrho) bind(c, name="xc_lda_exc_vxc")
      import :: c_ptr, c_size_t, c_double
      type(c_ptr), value :: p
      integer(c_size_t), value :: np
      real(c_double), intent(in) :: rho(*)
      real(c_double), intent(out) :: zk(*), vrho(*)
    end subroutine c_xc_lda_exc_vxc

    subroutine c_xc_lda_fxc(p, np, rho, v2rho2) bind(c, name="xc_lda_fxc")
      import :: c_ptr, c_size_t, c_double
      type(c_ptr), value :: p
      integer(c_size_t), value :: np
      real(c_double), intent(in) :: rho(*)
      real(c_double), intent(out) :: v2rho2(*)
    end subroutine c_xc_lda_fxc

    subroutine c_xc_lda_kxc(p, np, rho, v3rho3) bind(c, name="xc_lda_kxc")
      import :: c_ptr, c_size_t, c_double
      type(c_ptr), value :: p
      integer(c_size_t), value :: np
      real(c_double), intent(in) :: rho(*)
      real(c_double), intent(out) :: v3rho3(*)
    end subroutine c_xc_lda_kxc

    subroutine c_xc_lda_lxc(p, np, rho, v4rho4) bind(c, name="xc_lda_lxc")
      import :: c_ptr, c_size_t, c_double
      type(c_ptr), value :: p
      integer(c_size_t), value :: np
      real(c_double), intent(in) :: rho(*)
      real(c_double), intent(out) :: v4rho4(*)
    end subroutine c_xc_lda_lxc

    subroutine c_xc_gga_exc(p, np, rho, sigma, zk) bind(c, name="xc_gga_exc")
      import :: c_ptr, c_size_t, c_double
      type(c_ptr), value :: p
      integer(c_size_t), value :: np
      real(c_double), intent(in) :: rho(*), sigma(*)
      real(c_double), intent(out) :: zk(*)
    end subroutine c_xc_gga_exc

    subroutine c_xc_gga_vxc(p, np, rho, sigma, vrho, vsigma) bind(c, name="xc_gga_vxc")
      import :: c_ptr, c_size_t, c_double
      type(c_ptr), value :: p
      integer(c_size_t), value :: np
      real(c_double), intent(in) :: rho(*), sigma(*)
      real(c_double), intent(out) :: vrho(*), vsigma(*)
    end subroutine c_xc_gga_vxc

    subroutine c_xc_gga_exc_vxc(p, np, rho, sigma, zk, vrho, vsigma) bind(c, name="xc_gga_exc_vxc")
      import :: c_ptr, c_size_t, c_double
      type(c_ptr), value :: p
      integer(c_size_t), value :: np
      real(c_double), intent(in) :: rho(*), sigma(*)
      real(c_double), intent(out) :: zk(*), vrho(*), vsigma(*)
    end subroutine c_xc_gga_exc_vxc

    subroutine c_xc_gga_fxc(p, np, rho, sigma, v2rho2, v2rhosigma, v2sigma2) bind(c, name="xc_gga_fxc")
      import :: c_ptr, c_size_t, c_double
      type(c_ptr), value :: p
      integer(c_size_t), value :: np
      real(c_double), intent(in) :: rho(*), sigma(*)
      real(c_double), intent(out) :: v2rho2(*), v2rhosigma(*), v2sigma2(*)
    end subroutine c_xc_gga_fxc

    subroutine c_xc_gga_kxc(p, np, rho, sigma, v3rho3, v3rho2sigma, v3rhosigma2, v3sigma3) &
        bind(c, name="xc_gga_kxc")
      import :: c_ptr, c_size_t, c_double
      type(c_ptr), value :: p
      integer(c_size_t), value :: np
      real(c_double), intent(in) :: rho(*), sigma(*)
      real(c_double), intent(out) :: v3rho3(*), v3rho2sigma(*), v3rhosigma2(*), v3sigma3(*)
    end subroutine c_xc_gga_kxc

    subroutine c_xc_gga_lxc(p, np, rho, sigma, v4rho4, v4rho3sigma, v4rho2sigma2, v4rhosigma3, v4sigma4) &
        bind(c, name="xc_gga_lxc")
      import :: c_ptr, c_size_t, c_double
      type(c_ptr), value :: p
      integer(c_size_t), value :: np
      real(c_double), intent(in) :: rho(*), sigma(*)
      real(c_double), intent(out) :: v4rho4(*), v4rho3sigma(*), v4rho2sigma2(*), v4rhosigma3(*), v4sigma4(*)
    end subroutine c_xc_gga_lxc

    subroutine c_xc_mgga_exc(p, np, rho, sigma, lapl, tau, zk) bind(c, name="xc_mgga_exc")
      import :: c_ptr, c_size_t, c_double
      type(c_ptr), value :: p
      integer(c_size_t), value :: np
      real(c_double), intent(in) :: rho(*), sigma(*), lapl(*), tau(*)
      real(c_double), intent(out) :: zk(*)
    end subroutine c_xc_mgga_exc

    subroutine c_xc_mgga_vxc(p, np, rho, sigma, lapl, tau, vrho, vsigma, vlapl, vtau) &
        bind(c, name="xc_mgga_vxc")
      import :: c_ptr, c_size_t, c_double
      type(c_ptr), value :: p
      integer(c_size_t), value :: np
      real(c_double), intent(in) :: rho(*), sigma(*), lapl(*), tau(*)
      real(c_double), intent(out) :: vrho(*), vsigma(*), vlapl(*), vtau(*)
    end subroutine c_xc_mgga_vxc

    subroutine c_xc_mgga_exc_vxc(p, np, rho, sigma, lapl, tau, zk, vrho, vsigma, vlapl, vtau) &
        bind(c, name="xc_mgga_exc_vxc")
      import :: c_ptr, c_size_t, c_double
      type(c_ptr), value :: p
      integer(c_size_t), value :: np
      real(c_double), intent(in) :: rho(*), sigma(*), lapl(*), tau(*)
      real(c_double), intent(out) :: zk(*), vrho(*), vsigma(*), vlapl(*), vtau(*)
    end subroutine c_xc_mgga_exc_vxc

    subroutine c_xc_mgga_fxc(p, np, rho, sigma, lapl, tau, &
        v2rho2, v2rhosigma, v2rholapl, v2rhotau, v2sigma2, &
        v2sigmalapl, v2sigmatau, v2lapl2, v2lapltau, v2tau2) bind(c, name="xc_mgga_fxc")
      import :: c_ptr, c_size_t, c_double
      type(c_ptr), value :: p
      integer(c_size_t), value :: np
      real(c_double), intent(in) :: rho(*), sigma(*), lapl(*), tau(*)
      real(c_double), intent(out) :: v2rho2(*), v2rhosigma(*), v2rholapl(*), v2rhotau(*)
      real(c_double), intent(out) :: v2sigma2(*), v2sigmalapl(*), v2sigmatau(*)
      real(c_double), intent(out) :: v2lapl2(*), v2lapltau(*), v2tau2(*)
    end subroutine c_xc_mgga_fxc

    subroutine c_xc_mgga_kxc(p, np, rho, sigma, lapl, tau, &
        v3rho3, v3rho2sigma, v3rho2lapl, v3rho2tau, v3rhosigma2, &
        v3rhosigmalapl, v3rhosigmatau, v3rholapl2, v3rholapltau, v3rhotau2, &
        v3sigma3, v3sigma2lapl, v3sigma2tau, v3sigmalapl2, v3sigmalapltau, &
        v3sigmatau2, v3lapl3, v3lapl2tau, v3lapltau2, v3tau3) bind(c, name="xc_mgga_kxc")
      import :: c_ptr, c_size_t, c_double
      type(c_ptr), value :: p
      integer(c_size_t), value :: np
      real(c_double), intent(in) :: rho(*), sigma(*), lapl(*), tau(*)
      real(c_double), intent(out) :: v3rho3(*), v3rho2sigma(*), v3rho2lapl(*), v3rho2tau(*)
      real(c_double), intent(out) :: v3rhosigma2(*), v3rhosigmalapl(*), v3rhosigmatau(*)
      real(c_double), intent(out) :: v3rholapl2(*), v3rholapltau(*), v3rhotau2(*)
      real(c_double), intent(out) :: v3sigma3(*), v3sigma2lapl(*), v3sigma2tau(*)
      real(c_double), intent(out) :: v3sigmalapl2(*), v3sigmalapltau(*), v3sigmatau2(*)
      real(c_double), intent(out) :: v3lapl3(*), v3lapl2tau(*), v3lapltau2(*), v3tau3(*)
    end subroutine c_xc_mgga_kxc
  end interface

contains

  subroutine xc_f03_version(major, minor, micro)
    integer(c_int), intent(out) :: major, minor, micro
    call c_xc_version(major, minor, micro)
  end subroutine xc_f03_version

  integer(c_int) function xc_f03_functional_get_number(name)
    character(len=*), intent(in) :: name
    xc_f03_functional_get_number = c_xc_functional_get_number(trim(name) // c_null_char)
  end function xc_f03_functional_get_number

  integer(c_int) function xc_f03_number_of_functionals()
    xc_f03_number_of_functionals = c_xc_number_of_functionals()
  end function xc_f03_number_of_functionals

  subroutine xc_f03_available_functional_numbers(list)
    integer(c_int), intent(out) :: list(*)
    call c_xc_available_functional_numbers(list)
  end subroutine xc_f03_available_functional_numbers

  subroutine xc_f03_func_init(p, functional, nspin, err)
    type(xc_f03_func_t), intent(out) :: p
    integer(c_int), intent(in) :: functional, nspin
    integer(c_int), intent(out), optional :: err
    integer(c_int) :: rc
    p%ptr = c_xc_func_alloc()
    rc = c_xc_func_init(p%ptr, functional, nspin)
    if (present(err)) err = rc
  end subroutine xc_f03_func_init

  subroutine xc_f03_func_end(p)
    type(xc_f03_func_t), intent(inout) :: p
    if (c_associated(p%ptr)) then
      call c_xc_func_end(p%ptr)
      call c_xc_func_free(p%ptr)
      p%ptr = c_null_ptr
    end if
  end subroutine xc_f03_func_end

  type(xc_f03_func_info_t) function xc_f03_func_get_info(p)
    type(xc_f03_func_t), intent(in) :: p
    xc_f03_func_get_info%ptr = c_xc_func_get_info(p%ptr)
  end function xc_f03_func_get_info

  integer(c_int) function xc_f03_func_info_get_number(info)
    type(xc_f03_func_info_t), intent(in) :: info
    xc_f03_func_info_get_number = c_xc_func_info_get_number(info%ptr)
  end function xc_f03_func_info_get_number

  integer(c_int) function xc_f03_func_info_get_kind(info)
    type(xc_f03_func_info_t), intent(in) :: info
    xc_f03_func_info_get_kind = c_xc_func_info_get_kind(info%ptr)
  end function xc_f03_func_info_get_kind

  integer(c_int) function xc_f03_func_info_get_family(info)
    type(xc_f03_func_info_t), intent(in) :: info
    xc_f03_func_info_get_family = c_xc_func_info_get_family(info%ptr)
  end function xc_f03_func_info_get_family

  integer(c_int) function xc_f03_func_info_get_flags(info)
    type(xc_f03_func_info_t), intent(in) :: info
    xc_f03_func_info_get_flags = c_xc_func_info_get_flags(info%ptr)
  end function xc_f03_func_info_get_flags

  real(c_double) function xc_f03_hyb_exx_coef(p)
    type(xc_f03_func_t), intent(in) :: p
    xc_f03_hyb_exx_coef = c_xc_hyb_exx_coef(p%ptr)
  end function xc_f03_hyb_exx_coef

  subroutine xc_f03_hyb_cam_coef(p, omega, alpha, beta)
    type(xc_f03_func_t), intent(in) :: p
    real(c_double), intent(out) :: omega, alpha, beta
    call c_xc_hyb_cam_coef(p%ptr, omega, alpha, beta)
  end subroutine xc_f03_hyb_cam_coef

  subroutine xc_f03_nlc_coef(p, nlc_b, nlc_c)
    type(xc_f03_func_t), intent(in) :: p
    real(c_double), intent(out) :: nlc_b, nlc_c
    call c_xc_nlc_coef(p%ptr, nlc_b, nlc_c)
  end subroutine xc_f03_nlc_coef

  subroutine xc_f03_func_set_dens_threshold(p, t_dens)
    type(xc_f03_func_t), intent(inout) :: p
    real(c_double), intent(in) :: t_dens
    call c_xc_func_set_dens_threshold(p%ptr, t_dens)
  end subroutine xc_f03_func_set_dens_threshold

  subroutine xc_f03_func_set_ext_params(p, ext_params)
    type(xc_f03_func_t), intent(inout) :: p
    real(c_double), intent(in) :: ext_params(*)
    call c_xc_func_set_ext_params(p%ptr, ext_params)
  end subroutine xc_f03_func_set_ext_params

  subroutine xc_f03_func_set_ext_params_name(p, name, par)
    type(xc_f03_func_t), intent(inout) :: p
    character(len=*), intent(in) :: name
    real(c_double), intent(in) :: par
    call c_xc_func_set_ext_params_name(p%ptr, trim(name) // c_null_char, par)
  end subroutine xc_f03_func_set_ext_params_name

  subroutine xc_f03_lda_exc(p, np, rho, zk)
    type(xc_f03_func_t), intent(in) :: p
    integer(c_size_t), intent(in) :: np
    real(c_double), intent(in) :: rho(*)
    real(c_double), intent(out) :: zk(*)
    call c_xc_lda_exc(p%ptr, np, rho, zk)
  end subroutine xc_f03_lda_exc

  subroutine xc_f03_lda_vxc(p, np, rho, vrho)
    type(xc_f03_func_t), intent(in) :: p
    integer(c_size_t), intent(in) :: np
    real(c_double), intent(in) :: rho(*)
    real(c_double), intent(out) :: vrho(*)
    call c_xc_lda_vxc(p%ptr, np, rho, vrho)
  end subroutine xc_f03_lda_vxc

  subroutine xc_f03_lda_exc_vxc(p, np, rho, zk, vrho)
    type(xc_f03_func_t), intent(in) :: p
    integer(c_size_t), intent(in) :: np
    real(c_double), intent(in) :: rho(*)
    real(c_double), intent(out) :: zk(*), vrho(*)
    call c_xc_lda_exc_vxc(p%ptr, np, rho, zk, vrho)
  end subroutine xc_f03_lda_exc_vxc

  subroutine xc_f03_lda_fxc(p, np, rho, v2rho2)
    type(xc_f03_func_t), intent(in) :: p
    integer(c_size_t), intent(in) :: np
    real(c_double), intent(in) :: rho(*)
    real(c_double), intent(out) :: v2rho2(*)
    call c_xc_lda_fxc(p%ptr, np, rho, v2rho2)
  end subroutine xc_f03_lda_fxc

  subroutine xc_f03_lda_kxc(p, np, rho, v3rho3)
    type(xc_f03_func_t), intent(in) :: p
    integer(c_size_t), intent(in) :: np
    real(c_double), intent(in) :: rho(*)
    real(c_double), intent(out) :: v3rho3(*)
    call c_xc_lda_kxc(p%ptr, np, rho, v3rho3)
  end subroutine xc_f03_lda_kxc

  subroutine xc_f03_lda_lxc(p, np, rho, v4rho4)
    type(xc_f03_func_t), intent(in) :: p
    integer(c_size_t), intent(in) :: np
    real(c_double), intent(in) :: rho(*)
    real(c_double), intent(out) :: v4rho4(*)
    call c_xc_lda_lxc(p%ptr, np, rho, v4rho4)
  end subroutine xc_f03_lda_lxc

  subroutine xc_f03_gga_exc(p, np, rho, sigma, zk)
    type(xc_f03_func_t), intent(in) :: p
    integer(c_size_t), intent(in) :: np
    real(c_double), intent(in) :: rho(*), sigma(*)
    real(c_double), intent(out) :: zk(*)
    call c_xc_gga_exc(p%ptr, np, rho, sigma, zk)
  end subroutine xc_f03_gga_exc

  subroutine xc_f03_gga_vxc(p, np, rho, sigma, vrho, vsigma)
    type(xc_f03_func_t), intent(in) :: p
    integer(c_size_t), intent(in) :: np
    real(c_double), intent(in) :: rho(*), sigma(*)
    real(c_double), intent(out) :: vrho(*), vsigma(*)
    call c_xc_gga_vxc(p%ptr, np, rho, sigma, vrho, vsigma)
  end subroutine xc_f03_gga_vxc

  subroutine xc_f03_gga_exc_vxc(p, np, rho, sigma, zk, vrho, vsigma)
    type(xc_f03_func_t), intent(in) :: p
    integer(c_size_t), intent(in) :: np
    real(c_double), intent(in) :: rho(*), sigma(*)
    real(c_double), intent(out) :: zk(*), vrho(*), vsigma(*)
    call c_xc_gga_exc_vxc(p%ptr, np, rho, sigma, zk, vrho, vsigma)
  end subroutine xc_f03_gga_exc_vxc

  subroutine xc_f03_gga_fxc(p, np, rho, sigma, v2rho2, v2rhosigma, v2sigma2)
    type(xc_f03_func_t), intent(in) :: p
    integer(c_size_t), intent(in) :: np
    real(c_double), intent(in) :: rho(*), sigma(*)
    real(c_double), intent(out) :: v2rho2(*), v2rhosigma(*), v2sigma2(*)
    call c_xc_gga_fxc(p%ptr, np, rho, sigma, v2rho2, v2rhosigma, v2sigma2)
  end subroutine xc_f03_gga_fxc

  subroutine xc_f03_gga_kxc(p, np, rho, sigma, v3rho3, v3rho2sigma, v3rhosigma2, v3sigma3)
    type(xc_f03_func_t), intent(in) :: p
    integer(c_size_t), intent(in) :: np
    real(c_double), intent(in) :: rho(*), sigma(*)
    real(c_double), intent(out) :: v3rho3(*), v3rho2sigma(*), v3rhosigma2(*), v3sigma3(*)
    call c_xc_gga_kxc(p%ptr, np, rho, sigma, v3rho3, v3rho2sigma, v3rhosigma2, v3sigma3)
  end subroutine xc_f03_gga_kxc

  subroutine xc_f03_gga_lxc(p, np, rho, sigma, v4rho4, v4rho3sigma, v4rho2sigma2, v4rhosigma3, v4sigma4)
    type(xc_f03_func_t), intent(in) :: p
    integer(c_size_t), intent(in) :: np
    real(c_double), intent(in) :: rho(*), sigma(*)
    real(c_double), intent(out) :: v4rho4(*), v4rho3sigma(*), v4rho2sigma2(*), v4rhosigma3(*), v4sigma4(*)
    call c_xc_gga_lxc(p%ptr, np, rho, sigma, v4rho4, v4rho3sigma, v4rho2sigma2, v4rhosigma3, v4sigma4)
  end subroutine xc_f03_gga_lxc

  subroutine xc_f03_mgga_exc(p, np, rho, sigma, lapl, tau, zk)
    type(xc_f03_func_t), intent(in) :: p
    integer(c_size_t), intent(in) :: np
    real(c_double), intent(in) :: rho(*), sigma(*), lapl(*), tau(*)
    real(c_double), intent(out) :: zk(*)
    call c_xc_mgga_exc(p%ptr, np, rho, sigma, lapl, tau, zk)
  end subroutine xc_f03_mgga_exc

  subroutine xc_f03_mgga_vxc(p, np, rho, sigma, lapl, tau, vrho, vsigma, vlapl, vtau)
    type(xc_f03_func_t), intent(in) :: p
    integer(c_size_t), intent(in) :: np
    real(c_double), intent(in) :: rho(*), sigma(*), lapl(*), tau(*)
    real(c_double), intent(out) :: vrho(*), vsigma(*), vlapl(*), vtau(*)
    call c_xc_mgga_vxc(p%ptr, np, rho, sigma, lapl, tau, vrho, vsigma, vlapl, vtau)
  end subroutine xc_f03_mgga_vxc

  subroutine xc_f03_mgga_exc_vxc(p, np, rho, sigma, lapl, tau, zk, vrho, vsigma, vlapl, vtau)
    type(xc_f03_func_t), intent(in) :: p
    integer(c_size_t), intent(in) :: np
    real(c_double), intent(in) :: rho(*), sigma(*), lapl(*), tau(*)
    real(c_double), intent(out) :: zk(*), vrho(*), vsigma(*), vlapl(*), vtau(*)
    call c_xc_mgga_exc_vxc(p%ptr, np, rho, sigma, lapl, tau, zk, vrho, vsigma, vlapl, vtau)
  end subroutine xc_f03_mgga_exc_vxc

  subroutine xc_f03_mgga_fxc(p, np, rho, sigma, lapl, tau, &
      v2rho2, v2rhosigma, v2rholapl, v2rhotau, v2sigma2, &
      v2sigmalapl, v2sigmatau, v2lapl2, v2lapltau, v2tau2)
    type(xc_f03_func_t), intent(in) :: p
    integer(c_size_t), intent(in) :: np
    real(c_double), intent(in) :: rho(*), sigma(*), lapl(*), tau(*)
    real(c_double), intent(out) :: v2rho2(*), v2rhosigma(*), v2rholapl(*), v2rhotau(*)
    real(c_double), intent(out) :: v2sigma2(*), v2sigmalapl(*), v2sigmatau(*)
    real(c_double), intent(out) :: v2lapl2(*), v2lapltau(*), v2tau2(*)
    call c_xc_mgga_fxc(p%ptr, np, rho, sigma, lapl, tau, &
        v2rho2, v2rhosigma, v2rholapl, v2rhotau, v2sigma2, &
        v2sigmalapl, v2sigmatau, v2lapl2, v2lapltau, v2tau2)
  end subroutine xc_f03_mgga_fxc

  subroutine xc_f03_mgga_kxc(p, np, rho, sigma, lapl, tau, &
      v3rho3, v3rho2sigma, v3rho2lapl, v3rho2tau, v3rhosigma2, &
      v3rhosigmalapl, v3rhosigmatau, v3rholapl2, v3rholapltau, v3rhotau2, &
      v3sigma3, v3sigma2lapl, v3sigma2tau, v3sigmalapl2, v3sigmalapltau, &
      v3sigmatau2, v3lapl3, v3lapl2tau, v3lapltau2, v3tau3)
    type(xc_f03_func_t), intent(in) :: p
    integer(c_size_t), intent(in) :: np
    real(c_double), intent(in) :: rho(*), sigma(*), lapl(*), tau(*)
    real(c_double), intent(out) :: v3rho3(*), v3rho2sigma(*), v3rho2lapl(*), v3rho2tau(*)
    real(c_double), intent(out) :: v3rhosigma2(*), v3rhosigmalapl(*), v3rhosigmatau(*)
    real(c_double), intent(out) :: v3rholapl2(*), v3rholapltau(*), v3rhotau2(*)
    real(c_double), intent(out) :: v3sigma3(*), v3sigma2lapl(*), v3sigma2tau(*)
    real(c_double), intent(out) :: v3sigmalapl2(*), v3sigmalapltau(*), v3sigmatau2(*)
    real(c_double), intent(out) :: v3lapl3(*), v3lapl2tau(*), v3lapltau2(*), v3tau3(*)
    call c_xc_mgga_kxc(p%ptr, np, rho, sigma, lapl, tau, &
        v3rho3, v3rho2sigma, v3rho2lapl, v3rho2tau, v3rhosigma2, &
        v3rhosigmalapl, v3rhosigmatau, v3rholapl2, v3rholapltau, v3rhotau2, &
        v3sigma3, v3sigma2lapl, v3sigma2tau, v3sigmalapl2, v3sigmalapltau, &
        v3sigmatau2, v3lapl3, v3lapl2tau, v3lapltau2, v3tau3)
  end subroutine xc_f03_mgga_kxc

end module xc_f03_lib_m
