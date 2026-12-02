"""ctypes wrapper around librustxc providing a drop-in pylibxc-compatible API."""

from __future__ import annotations

import ctypes
import os
import platform
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple, Union

import numpy as np

XC_UNPOLARIZED = 1
XC_POLARIZED = 2

XC_FAMILY_LDA = 1
XC_FAMILY_GGA = 2
XC_FAMILY_MGGA = 4
XC_FAMILY_HYB_GGA = 32
XC_FAMILY_HYB_MGGA = 64
XC_FAMILY_HYB_LDA = 128

_c_double_p = ctypes.POINTER(ctypes.c_double)
_c_int_p = ctypes.POINTER(ctypes.c_int)
_c_void_p = ctypes.c_void_p
_c_char_p = ctypes.c_char_p
_c_size_t = ctypes.c_size_t
_c_int = ctypes.c_int
_c_double = ctypes.c_double

_LIB_CACHE: Optional[ctypes.CDLL] = None


def _default_lib_names() -> List[str]:
    sys = platform.system()
    if sys == "Darwin":
        return ["librustxc.dylib"]
    if sys == "Windows":
        return ["rustxc.dll", "librustxc.dll"]
    return ["librustxc.so"]


def load_library(path: Optional[Union[str, os.PathLike]] = None) -> ctypes.CDLL:
    """Load `librustxc` and configure ctypes function signatures."""
    global _LIB_CACHE
    if path is None and _LIB_CACHE is not None:
        return _LIB_CACHE

    candidates: List[Path] = []
    if path is not None:
        candidates.append(Path(path))
    env_path = os.environ.get("RUSTXC_LIB")
    if env_path:
        candidates.append(Path(env_path))

    repo_root = Path(__file__).resolve().parents[2]
    for name in _default_lib_names():
        for profile in ("release", "release-fast", "debug"):
            candidates.append(repo_root / "target" / profile / name)

    lib: Optional[ctypes.CDLL] = None
    last_err: Optional[Exception] = None
    for cand in candidates:
        if cand.is_file():
            try:
                lib = ctypes.CDLL(str(cand))
                break
            except OSError as exc:
                last_err = exc

    if lib is None:
        for name in _default_lib_names():
            try:
                lib = ctypes.CDLL(name)
                break
            except OSError as exc:
                last_err = exc

    if lib is None:
        raise OSError(
            "Could not locate librustxc shared library. Build it with "
            "`cargo build --release` or set RUSTXC_LIB=/path/to/librustxc.so."
        ) from last_err

    _configure_signatures(lib)
    if path is None:
        _LIB_CACHE = lib
    return lib


def _configure_signatures(lib: ctypes.CDLL) -> None:
    lib.xc_version_string.argtypes = []
    lib.xc_version_string.restype = _c_char_p

    lib.xc_functional_get_number.argtypes = [_c_char_p]
    lib.xc_functional_get_number.restype = _c_int

    lib.xc_functional_get_name.argtypes = [_c_int]
    lib.xc_functional_get_name.restype = _c_void_p

    lib.xc_free_name.argtypes = [_c_void_p]
    lib.xc_free_name.restype = None

    lib.xc_number_of_functionals.argtypes = []
    lib.xc_number_of_functionals.restype = _c_int

    lib.xc_maximum_name_length.argtypes = []
    lib.xc_maximum_name_length.restype = _c_int

    lib.xc_available_functional_numbers.argtypes = [_c_int_p]
    lib.xc_available_functional_numbers.restype = None

    lib.xc_func_alloc.argtypes = []
    lib.xc_func_alloc.restype = _c_void_p

    lib.xc_func_free.argtypes = [_c_void_p]
    lib.xc_func_free.restype = None

    lib.xc_func_init.argtypes = [_c_void_p, _c_int, _c_int]
    lib.xc_func_init.restype = _c_int

    lib.xc_func_end.argtypes = [_c_void_p]
    lib.xc_func_end.restype = None

    lib.xc_func_get_info.argtypes = [_c_void_p]
    lib.xc_func_get_info.restype = _c_void_p

    lib.xc_func_info_get_number.argtypes = [_c_void_p]
    lib.xc_func_info_get_number.restype = _c_int
    lib.xc_func_info_get_kind.argtypes = [_c_void_p]
    lib.xc_func_info_get_kind.restype = _c_int
    lib.xc_func_info_get_family.argtypes = [_c_void_p]
    lib.xc_func_info_get_family.restype = _c_int
    lib.xc_func_info_get_flags.argtypes = [_c_void_p]
    lib.xc_func_info_get_flags.restype = _c_int

    lib.xc_hyb_exx_coef.argtypes = [_c_void_p]
    lib.xc_hyb_exx_coef.restype = _c_double
    lib.xc_hyb_cam_coef.argtypes = [_c_void_p, _c_double_p, _c_double_p, _c_double_p]
    lib.xc_hyb_cam_coef.restype = None
    lib.xc_nlc_coef.argtypes = [_c_void_p, _c_double_p, _c_double_p]
    lib.xc_nlc_coef.restype = None

    lib.xc_func_set_dens_threshold.argtypes = [_c_void_p, _c_double]
    lib.xc_func_set_zeta_threshold.argtypes = [_c_void_p, _c_double]
    lib.xc_func_set_sigma_threshold.argtypes = [_c_void_p, _c_double]
    lib.xc_func_set_tau_threshold.argtypes = [_c_void_p, _c_double]
    lib.xc_func_set_fhc_enforcement.argtypes = [_c_void_p, _c_int]

    lib.xc_func_info_get_n_ext_params.argtypes = [_c_void_p]
    lib.xc_func_info_get_n_ext_params.restype = _c_int
    lib.xc_func_info_get_ext_params_name.argtypes = [_c_void_p, _c_int]
    lib.xc_func_info_get_ext_params_name.restype = _c_char_p
    lib.xc_func_info_get_ext_params_default_value.argtypes = [_c_void_p, _c_int]
    lib.xc_func_info_get_ext_params_default_value.restype = _c_double
    lib.xc_func_set_ext_params.argtypes = [_c_void_p, _c_double_p]
    lib.xc_func_set_ext_params_name.argtypes = [_c_void_p, _c_char_p, _c_double]
    lib.xc_func_get_ext_params_value.argtypes = [_c_void_p, _c_int]
    lib.xc_func_get_ext_params_value.restype = _c_double
    lib.xc_func_get_ext_params_name.argtypes = [_c_void_p, _c_char_p]
    lib.xc_func_get_ext_params_name.restype = _c_double

    # LDA
    lib.xc_lda_exc.argtypes = [_c_void_p, _c_size_t, _c_double_p, _c_double_p]
    lib.xc_lda_vxc.argtypes = [_c_void_p, _c_size_t, _c_double_p, _c_double_p]
    lib.xc_lda_exc_vxc.argtypes = [_c_void_p, _c_size_t, _c_double_p, _c_double_p, _c_double_p]
    lib.xc_lda_fxc.argtypes = [_c_void_p, _c_size_t, _c_double_p, _c_double_p]
    lib.xc_lda_kxc.argtypes = [_c_void_p, _c_size_t, _c_double_p, _c_double_p]
    lib.xc_lda_lxc.argtypes = [_c_void_p, _c_size_t, _c_double_p, _c_double_p]

    # GGA
    lib.xc_gga_exc.argtypes = [_c_void_p, _c_size_t, _c_double_p, _c_double_p, _c_double_p]
    lib.xc_gga_vxc.argtypes = [
        _c_void_p, _c_size_t, _c_double_p, _c_double_p, _c_double_p, _c_double_p
    ]
    lib.xc_gga_exc_vxc.argtypes = [
        _c_void_p, _c_size_t, _c_double_p, _c_double_p, _c_double_p, _c_double_p, _c_double_p
    ]
    lib.xc_gga_fxc.argtypes = [
        _c_void_p, _c_size_t, _c_double_p, _c_double_p, _c_double_p, _c_double_p, _c_double_p
    ]
    lib.xc_gga_kxc.argtypes = [
        _c_void_p, _c_size_t, _c_double_p, _c_double_p,
        _c_double_p, _c_double_p, _c_double_p, _c_double_p,
    ]
    lib.xc_gga_lxc.argtypes = [
        _c_void_p, _c_size_t, _c_double_p, _c_double_p,
        _c_double_p, _c_double_p, _c_double_p, _c_double_p, _c_double_p,
    ]

    # MGGA
    lib.xc_mgga_exc.argtypes = [
        _c_void_p, _c_size_t, _c_double_p, _c_double_p, _c_double_p, _c_double_p, _c_double_p
    ]
    lib.xc_mgga_vxc.argtypes = [
        _c_void_p, _c_size_t, _c_double_p, _c_double_p, _c_double_p, _c_double_p,
        _c_double_p, _c_double_p, _c_double_p, _c_double_p,
    ]
    lib.xc_mgga_exc_vxc.argtypes = [
        _c_void_p, _c_size_t, _c_double_p, _c_double_p, _c_double_p, _c_double_p,
        _c_double_p, _c_double_p, _c_double_p, _c_double_p, _c_double_p,
    ]
    lib.xc_mgga_fxc.argtypes = [_c_void_p, _c_size_t] + [_c_double_p] * 14
    lib.xc_mgga_kxc.argtypes = [_c_void_p, _c_size_t] + [_c_double_p] * 24
    lib.xc_mgga_lxc.argtypes = [_c_void_p, _c_size_t] + [_c_double_p] * 39


def version() -> str:
    """Return the LibXC-compatible version string (e.g. '7.1.2')."""
    return load_library().xc_version_string().decode("utf-8")


def available_functional_numbers() -> List[int]:
    """Return a list of all available functional IDs."""
    lib = load_library()
    n = lib.xc_number_of_functionals()
    buf = (_c_int * n)()
    lib.xc_available_functional_numbers(buf)
    return list(buf)


def functional_name(func_id: int) -> str:
    """Return the LibXC codename for a given functional ID."""
    lib = load_library()
    ptr = lib.xc_functional_get_name(int(func_id))
    if not ptr:
        raise KeyError(f"Unknown functional ID: {func_id}")
    try:
        return ctypes.cast(ptr, _c_char_p).value.decode("utf-8")
    finally:
        lib.xc_free_name(ptr)


def available_functional_names() -> List[str]:
    """Return a list of all available functional codenames."""
    return [functional_name(fid) for fid in available_functional_numbers()]


def functional_id(name: str) -> int:
    """Return the LibXC functional ID for a given codename (case-insensitive)."""
    fid = load_library().xc_functional_get_number(name.encode("utf-8"))
    if fid < 0:
        raise KeyError(f"Unknown functional name: {name!r}")
    return int(fid)


def _as_c_f64(arr: np.ndarray) -> Tuple[np.ndarray, ctypes.POINTER(ctypes.c_double)]:
    a = np.ascontiguousarray(arr, dtype=np.float64)
    return a, a.ctypes.data_as(_c_double_p)


def _alloc_out(np_pts: int, nch: int) -> Tuple[np.ndarray, ctypes.POINTER(ctypes.c_double)]:
    arr = np.zeros((np_pts, nch), dtype=np.float64)
    return arr, arr.ctypes.data_as(_c_double_p)


class RustXCFunctional:
    """Drop-in replacement for `pylibxc.LibXCFunctional` backed by pure-Rust `librustxc`."""

    def __init__(
        self,
        func_name_or_id: Union[str, int],
        spin: Union[str, int] = "unpolarized",
        *,
        lib_path: Optional[Union[str, os.PathLike]] = None,
    ) -> None:
        self._lib = load_library(lib_path)
        self._func_ptr: Optional[int] = None

        if isinstance(func_name_or_id, int):
            self._func_id = int(func_name_or_id)
        elif isinstance(func_name_or_id, str):
            self._func_id = self._lib.xc_functional_get_number(func_name_or_id.encode("utf-8"))
            if self._func_id < 0:
                raise KeyError(f"Functional {func_name_or_id!r} not found in rustxc")
        else:
            raise TypeError("func_name_or_id must be int or str")

        if isinstance(spin, str):
            s = spin.lower()
            if s in ("unpolarized", "unpol"):
                self._spin = XC_UNPOLARIZED
            elif s in ("polarized", "pol"):
                self._spin = XC_POLARIZED
            else:
                raise ValueError(f"Invalid spin string: {spin!r}")
        elif spin in (XC_UNPOLARIZED, XC_POLARIZED):
            self._spin = int(spin)
        else:
            raise ValueError(f"Invalid spin value: {spin!r}")

        ptr = self._lib.xc_func_alloc()
        if not ptr:
            raise MemoryError("xc_func_alloc failed")
        rc = self._lib.xc_func_init(ptr, self._func_id, self._spin)
        if rc != 0:
            self._lib.xc_func_free(ptr)
            raise ValueError(f"xc_func_init failed for functional {self._func_id} (rc={rc})")

        self._func_ptr = ptr
        self._info_ptr = self._lib.xc_func_get_info(ptr)
        self._family = int(self._lib.xc_func_info_get_family(self._info_ptr))
        self._kind = int(self._lib.xc_func_info_get_kind(self._info_ptr))
        self._flags = int(self._lib.xc_func_info_get_flags(self._info_ptr))

    def __del__(self) -> None:
        ptr = getattr(self, "_func_ptr", None)
        if ptr:
            self._lib.xc_func_end(ptr)
            self._lib.xc_func_free(ptr)
            self._func_ptr = None

    def get_number(self) -> int:
        return self._func_id

    def get_family(self) -> int:
        return self._family

    def get_kind(self) -> int:
        return self._kind

    def get_flags(self) -> int:
        return self._flags

    def get_hyb_exx_coef(self) -> float:
        return float(self._lib.xc_hyb_exx_coef(self._func_ptr))

    def get_cam_coef(self) -> Tuple[float, float, float]:
        om, al, be = _c_double(0.0), _c_double(0.0), _c_double(0.0)
        self._lib.xc_hyb_cam_coef(self._func_ptr, ctypes.byref(om), ctypes.byref(al), ctypes.byref(be))
        return (om.value, al.value, be.value)

    def get_nlc_coef(self) -> Tuple[float, float]:
        b, c = _c_double(0.0), _c_double(0.0)
        self._lib.xc_nlc_coef(self._func_ptr, ctypes.byref(b), ctypes.byref(c))
        return (b.value, c.value)

    def set_dens_threshold(self, val: float) -> None:
        self._lib.xc_func_set_dens_threshold(self._func_ptr, float(val))

    def set_zeta_threshold(self, val: float) -> None:
        self._lib.xc_func_set_zeta_threshold(self._func_ptr, float(val))

    def set_sigma_threshold(self, val: float) -> None:
        self._lib.xc_func_set_sigma_threshold(self._func_ptr, float(val))

    def set_tau_threshold(self, val: float) -> None:
        self._lib.xc_func_set_tau_threshold(self._func_ptr, float(val))

    def set_fhc_enforcement(self, enforce: bool) -> None:
        self._lib.xc_func_set_fhc_enforcement(self._func_ptr, int(bool(enforce)))

    def get_ext_param_names(self) -> List[str]:
        n = int(self._lib.xc_func_info_get_n_ext_params(self._info_ptr))
        out = []
        for i in range(n):
            raw = self._lib.xc_func_info_get_ext_params_name(self._info_ptr, i)
            out.append(raw.decode("utf-8") if raw else "")
        return out

    def get_ext_param_default_values(self) -> List[float]:
        n = int(self._lib.xc_func_info_get_n_ext_params(self._info_ptr))
        return [float(self._lib.xc_func_info_get_ext_params_default_value(self._info_ptr, i)) for i in range(n)]

    def set_ext_params(self, values: Sequence[float]) -> None:
        arr = np.ascontiguousarray(np.asarray(values, dtype=np.float64))
        expected = int(self._lib.xc_func_info_get_n_ext_params(self._info_ptr))
        if arr.size != expected:
            raise ValueError(
                f"Expected {expected} external parameters, got {arr.size}"
            )
        if not np.all(np.isfinite(arr)):
            raise ValueError("External parameters must all be finite numbers")
        ptr = arr.ctypes.data_as(_c_double_p)
        self._lib.xc_func_set_ext_params(self._func_ptr, ptr)

    def set_ext_params_name(self, name: str, val: float) -> None:
        fval = float(val)
        if not np.isfinite(fval):
            raise ValueError("External parameter value must be finite")
        self._lib.xc_func_set_ext_params_name(self._func_ptr, name.encode("utf-8"), fval)

    def get_ext_param_value(self, key: Union[int, str]) -> float:
        if isinstance(key, int):
            return float(self._lib.xc_func_get_ext_params_value(self._func_ptr, key))
        return float(self._lib.xc_func_get_ext_params_name(self._func_ptr, key.encode("utf-8")))

    def compute(
        self,
        inp: Union[Dict[str, np.ndarray], np.ndarray],
        do_exc: bool = True,
        do_vxc: bool = True,
        do_fxc: bool = False,
        do_kxc: bool = False,
        do_lxc: bool = False,
    ) -> Dict[str, np.ndarray]:
        """Evaluate functional energy density and derivatives, matching `pylibxc` output keys."""
        if not isinstance(inp, dict):
            inp = {"rho": inp}

        pol = self._spin == XC_POLARIZED
        nch = 2 if pol else 1
        sch = 3 if pol else 1

        rho_arr, rho_p = _as_c_f64(inp["rho"])
        if rho_arr.size % nch != 0:
            raise ValueError(f"rho size {rho_arr.size} is not divisible by spin channels {nch}")
        npts = rho_arr.size // nch

        ret: Dict[str, np.ndarray] = {}
        fam = self._family

        if fam in (XC_FAMILY_LDA, XC_FAMILY_HYB_LDA):
            if do_exc and do_vxc:
                zk, zk_p = _alloc_out(npts, 1)
                vr, vr_p = _alloc_out(npts, nch)
                self._lib.xc_lda_exc_vxc(self._func_ptr, npts, rho_p, zk_p, vr_p)
                ret["zk"] = zk
                ret["vrho"] = vr
            elif do_exc:
                zk, zk_p = _alloc_out(npts, 1)
                self._lib.xc_lda_exc(self._func_ptr, npts, rho_p, zk_p)
                ret["zk"] = zk
            elif do_vxc:
                vr, vr_p = _alloc_out(npts, nch)
                self._lib.xc_lda_vxc(self._func_ptr, npts, rho_p, vr_p)
                ret["vrho"] = vr

            if do_fxc:
                v2, v2_p = _alloc_out(npts, 3 if pol else 1)
                self._lib.xc_lda_fxc(self._func_ptr, npts, rho_p, v2_p)
                ret["v2rho2"] = v2

            if do_kxc:
                v3, v3_p = _alloc_out(npts, 4 if pol else 1)
                self._lib.xc_lda_kxc(self._func_ptr, npts, rho_p, v3_p)
                ret["v3rho3"] = v3

            if do_lxc:
                v4, v4_p = _alloc_out(npts, 5 if pol else 1)
                self._lib.xc_lda_lxc(self._func_ptr, npts, rho_p, v4_p)
                ret["v4rho4"] = v4

        elif fam in (XC_FAMILY_GGA, XC_FAMILY_HYB_GGA):
            sig_arr, sig_p = _as_c_f64(inp["sigma"])
            if sig_arr.size != npts * sch:
                raise ValueError(
                    f"sigma size {sig_arr.size} does not match expected {npts * sch} (npts={npts}, sch={sch})"
                )
            if do_exc and do_vxc:
                zk, zk_p = _alloc_out(npts, 1)
                vr, vr_p = _alloc_out(npts, nch)
                vs, vs_p = _alloc_out(npts, sch)
                self._lib.xc_gga_exc_vxc(self._func_ptr, npts, rho_p, sig_p, zk_p, vr_p, vs_p)
                ret["zk"] = zk
                ret["vrho"] = vr
                ret["vsigma"] = vs
            elif do_exc:
                zk, zk_p = _alloc_out(npts, 1)
                self._lib.xc_gga_exc(self._func_ptr, npts, rho_p, sig_p, zk_p)
                ret["zk"] = zk
            elif do_vxc:
                vr, vr_p = _alloc_out(npts, nch)
                vs, vs_p = _alloc_out(npts, sch)
                self._lib.xc_gga_vxc(self._func_ptr, npts, rho_p, sig_p, vr_p, vs_p)
                ret["vrho"] = vr
                ret["vsigma"] = vs

            if do_fxc:
                v2r2, v2r2_p = _alloc_out(npts, 3 if pol else 1)
                v2rs, v2rs_p = _alloc_out(npts, 6 if pol else 1)
                v2s2, v2s2_p = _alloc_out(npts, 6 if pol else 1)
                self._lib.xc_gga_fxc(self._func_ptr, npts, rho_p, sig_p, v2r2_p, v2rs_p, v2s2_p)
                ret["v2rho2"] = v2r2
                ret["v2rhosigma"] = v2rs
                ret["v2sigma2"] = v2s2

            if do_kxc:
                v3r3, v3r3_p = _alloc_out(npts, 4 if pol else 1)
                v3r2s, v3r2s_p = _alloc_out(npts, 9 if pol else 1)
                v3rs2, v3rs2_p = _alloc_out(npts, 12 if pol else 1)
                v3s3, v3s3_p = _alloc_out(npts, 10 if pol else 1)
                self._lib.xc_gga_kxc(
                    self._func_ptr, npts, rho_p, sig_p, v3r3_p, v3r2s_p, v3rs2_p, v3s3_p
                )
                ret["v3rho3"] = v3r3
                ret["v3rho2sigma"] = v3r2s
                ret["v3rhosigma2"] = v3rs2
                ret["v3sigma3"] = v3s3

            if do_lxc:
                v4r4, v4r4_p = _alloc_out(npts, 5 if pol else 1)
                v4r3s, v4r3s_p = _alloc_out(npts, 12 if pol else 1)
                v4r2s2, v4r2s2_p = _alloc_out(npts, 18 if pol else 1)
                v4rs3, v4rs3_p = _alloc_out(npts, 20 if pol else 1)
                v4s4, v4s4_p = _alloc_out(npts, 15 if pol else 1)
                self._lib.xc_gga_lxc(
                    self._func_ptr, npts, rho_p, sig_p,
                    v4r4_p, v4r3s_p, v4r2s2_p, v4rs3_p, v4s4_p,
                )
                ret["v4rho4"] = v4r4
                ret["v4rho3sigma"] = v4r3s
                ret["v4rho2sigma2"] = v4r2s2
                ret["v4rhosigma3"] = v4rs3
                ret["v4sigma4"] = v4s4

        elif fam in (XC_FAMILY_MGGA, XC_FAMILY_HYB_MGGA):
            sig_arr, sig_p = _as_c_f64(inp["sigma"])
            tau_arr, tau_p = _as_c_f64(inp["tau"])
            if sig_arr.size != npts * sch:
                raise ValueError(
                    f"sigma size {sig_arr.size} does not match expected {npts * sch} (npts={npts}, sch={sch})"
                )
            if tau_arr.size != npts * nch:
                raise ValueError(
                    f"tau size {tau_arr.size} does not match expected {npts * nch} (npts={npts}, nch={nch})"
                )
            has_lapl = "lapl" in inp and inp["lapl"] is not None
            if has_lapl:
                lapl_arr, lapl_p = _as_c_f64(inp["lapl"])
                if lapl_arr.size != npts * nch:
                    raise ValueError(
                        f"lapl size {lapl_arr.size} does not match expected {npts * nch} (npts={npts}, nch={nch})"
                    )
            else:
                lapl_p = _c_double_p()

            if do_exc and do_vxc:
                zk, zk_p = _alloc_out(npts, 1)
                vr, vr_p = _alloc_out(npts, nch)
                vs, vs_p = _alloc_out(npts, sch)
                vl, vl_p = _alloc_out(npts, nch) if has_lapl else (None, _c_double_p())
                vt, vt_p = _alloc_out(npts, nch)
                self._lib.xc_mgga_exc_vxc(
                    self._func_ptr, npts, rho_p, sig_p, lapl_p, tau_p, zk_p, vr_p, vs_p, vl_p, vt_p
                )
                ret["zk"] = zk
                ret["vrho"] = vr
                ret["vsigma"] = vs
                if vl is not None:
                    ret["vlapl"] = vl
                ret["vtau"] = vt
            elif do_exc:
                zk, zk_p = _alloc_out(npts, 1)
                self._lib.xc_mgga_exc(self._func_ptr, npts, rho_p, sig_p, lapl_p, tau_p, zk_p)
                ret["zk"] = zk
            elif do_vxc:
                vr, vr_p = _alloc_out(npts, nch)
                vs, vs_p = _alloc_out(npts, sch)
                vl, vl_p = _alloc_out(npts, nch) if has_lapl else (None, _c_double_p())
                vt, vt_p = _alloc_out(npts, nch)
                self._lib.xc_mgga_vxc(
                    self._func_ptr, npts, rho_p, sig_p, lapl_p, tau_p, vr_p, vs_p, vl_p, vt_p
                )
                ret["vrho"] = vr
                ret["vsigma"] = vs
                if vl is not None:
                    ret["vlapl"] = vl
                ret["vtau"] = vt

            if do_fxc:
                c3 = 3 if pol else 1
                c4 = 4 if pol else 1
                c6 = 6 if pol else 1
                specs = [
                    ("v2rho2", c3, True),
                    ("v2rhosigma", c6, True),
                    ("v2rholapl", c4, has_lapl),
                    ("v2rhotau", c4, True),
                    ("v2sigma2", c6, True),
                    ("v2sigmalapl", c6, has_lapl),
                    ("v2sigmatau", c6, True),
                    ("v2lapl2", c3, has_lapl),
                    ("v2lapltau", c4, has_lapl),
                    ("v2tau2", c3, True),
                ]
                ptrs = []
                for key, nc, active in specs:
                    if active:
                        arr, ptr = _alloc_out(npts, nc)
                        ret[key] = arr
                        ptrs.append(ptr)
                    else:
                        ptrs.append(_c_double_p())
                self._lib.xc_mgga_fxc(self._func_ptr, npts, rho_p, sig_p, lapl_p, tau_p, *ptrs)

            if do_kxc:
                specs3 = [
                    ("v3rho3", 4 if pol else 1, True),
                    ("v3rho2sigma", 9 if pol else 1, True),
                    ("v3rho2lapl", 6 if pol else 1, has_lapl),
                    ("v3rho2tau", 6 if pol else 1, True),
                    ("v3rhosigma2", 12 if pol else 1, True),
                    ("v3rhosigmalapl", 12 if pol else 1, has_lapl),
                    ("v3rhosigmatau", 12 if pol else 1, True),
                    ("v3rholapl2", 6 if pol else 1, has_lapl),
                    ("v3rholapltau", 8 if pol else 1, has_lapl),
                    ("v3rhotau2", 6 if pol else 1, True),
                    ("v3sigma3", 10 if pol else 1, True),
                    ("v3sigma2lapl", 12 if pol else 1, has_lapl),
                    ("v3sigma2tau", 12 if pol else 1, True),
                    ("v3sigmalapl2", 9 if pol else 1, has_lapl),
                    ("v3sigmalapltau", 12 if pol else 1, has_lapl),
                    ("v3sigmatau2", 9 if pol else 1, True),
                    ("v3lapl3", 4 if pol else 1, has_lapl),
                    ("v3lapl2tau", 6 if pol else 1, has_lapl),
                    ("v3lapltau2", 6 if pol else 1, has_lapl),
                    ("v3tau3", 4 if pol else 1, True),
                ]
                ptrs3 = []
                for key, nc, active in specs3:
                    if active:
                        arr, ptr = _alloc_out(npts, nc)
                        ret[key] = arr
                        ptrs3.append(ptr)
                    else:
                        ptrs3.append(_c_double_p())
                self._lib.xc_mgga_kxc(self._func_ptr, npts, rho_p, sig_p, lapl_p, tau_p, *ptrs3)

            if do_lxc:
                specs4 = [
                    ("v4rho4", 5 if pol else 1, True),
                    ("v4rho3sigma", 12 if pol else 1, True),
                    ("v4rho3lapl", 8 if pol else 1, has_lapl),
                    ("v4rho3tau", 8 if pol else 1, True),
                    ("v4rho2sigma2", 18 if pol else 1, True),
                    ("v4rho2sigmalapl", 18 if pol else 1, has_lapl),
                    ("v4rho2sigmatau", 18 if pol else 1, True),
                    ("v4rho2lapl2", 9 if pol else 1, has_lapl),
                    ("v4rho2lapltau", 12 if pol else 1, has_lapl),
                    ("v4rho2tau2", 9 if pol else 1, True),
                    ("v4rhosigma3", 20 if pol else 1, True),
                    ("v4rhosigma2lapl", 24 if pol else 1, has_lapl),
                    ("v4rhosigma2tau", 24 if pol else 1, True),
                    ("v4rhosigmalapl2", 18 if pol else 1, has_lapl),
                    ("v4rhosigmalapltau", 24 if pol else 1, has_lapl),
                    ("v4rhosigmatau2", 18 if pol else 1, True),
                    ("v4rholapl3", 8 if pol else 1, has_lapl),
                    ("v4rholapl2tau", 12 if pol else 1, has_lapl),
                    ("v4rholapltau2", 12 if pol else 1, has_lapl),
                    ("v4rhotau3", 8 if pol else 1, True),
                    ("v4sigma4", 15 if pol else 1, True),
                    ("v4sigma3lapl", 20 if pol else 1, has_lapl),
                    ("v4sigma3tau", 20 if pol else 1, True),
                    ("v4sigma2lapl2", 18 if pol else 1, has_lapl),
                    ("v4sigma2lapltau", 24 if pol else 1, has_lapl),
                    ("v4sigma2tau2", 18 if pol else 1, True),
                    ("v4sigmalapl3", 12 if pol else 1, has_lapl),
                    ("v4sigmalapl2tau", 18 if pol else 1, has_lapl),
                    ("v4sigmalapltau2", 18 if pol else 1, has_lapl),
                    ("v4sigmatau3", 12 if pol else 1, True),
                    ("v4lapl4", 5 if pol else 1, has_lapl),
                    ("v4lapl3tau", 8 if pol else 1, has_lapl),
                    ("v4lapl2tau2", 9 if pol else 1, has_lapl),
                    ("v4lapltau3", 8 if pol else 1, has_lapl),
                    ("v4tau4", 5 if pol else 1, True),
                ]
                ptrs4 = []
                for key, nc, active in specs4:
                    if active:
                        arr, ptr = _alloc_out(npts, nc)
                        ret[key] = arr
                        ptrs4.append(ptr)
                    else:
                        ptrs4.append(_c_double_p())
                self._lib.xc_mgga_lxc(self._func_ptr, npts, rho_p, sig_p, lapl_p, tau_p, *ptrs4)
        else:
            raise NotImplementedError(f"Unsupported family: {fam}")

        return ret
