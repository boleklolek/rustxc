/*
 * rustxc — Pure Rust drop-in C ABI header compatible with LibXC 7.1.2
 * SPDX-License-Identifier: MPL-2.0 OR Apache-2.0
 */

#ifndef RUSTXC_XC_H
#define RUSTXC_XC_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Spin polarization */
#define XC_UNPOLARIZED          1
#define XC_POLARIZED            2

/* Functional kinds */
#define XC_EXCHANGE             0
#define XC_CORRELATION          1
#define XC_EXCHANGE_CORRELATION 2
#define XC_KINETIC              3

/* Functional families (LibXC bitmasks) */
#define XC_FAMILY_UNKNOWN      -1
#define XC_FAMILY_LDA           1
#define XC_FAMILY_GGA           2
#define XC_FAMILY_MGGA          4
#define XC_FAMILY_HYB_GGA      32
#define XC_FAMILY_HYB_MGGA     64
#define XC_FAMILY_HYB_LDA     128

/* Opaque functional handles */
typedef struct xc_func_info_type {
    int functional_id;
} xc_func_info_type;

typedef struct xc_func_type xc_func_type;

/* Lifecycle */
xc_func_type *xc_func_alloc(void);
void xc_func_free(xc_func_type *p);
int  xc_func_init(xc_func_type *p, int functional_id, int nspin);
void xc_func_end(xc_func_type *p);
const xc_func_info_type *xc_func_get_info(const xc_func_type *p);

/* Metadata & catalog queries */
int    xc_func_info_get_number(const xc_func_info_type *info);
int    xc_func_info_get_kind(const xc_func_info_type *info);
int    xc_func_info_get_family(const xc_func_info_type *info);
int    xc_func_info_get_flags(const xc_func_info_type *info);
int    xc_number_of_functionals(void);
int    xc_maximum_name_length(void);
void   xc_available_functional_numbers(int *list);

/* Thresholds & external parameters */
void   xc_func_set_dens_threshold(xc_func_type *p, double t_dens);
void   xc_func_set_zeta_threshold(xc_func_type *p, double t_zeta);
void   xc_func_set_sigma_threshold(xc_func_type *p, double t_sigma);
void   xc_func_set_tau_threshold(xc_func_type *p, double t_tau);
void   xc_func_set_fhc_enforcement(xc_func_type *p, int on);
int    xc_func_info_get_n_ext_params(const xc_func_info_type *info);
const char *xc_func_info_get_ext_params_name(const xc_func_info_type *info, int number);
double xc_func_info_get_ext_params_default_value(const xc_func_info_type *info, int number);
void   xc_func_set_ext_params(xc_func_type *p, const double *ext_params);
void   xc_func_get_ext_params(const xc_func_type *p, double *ext_params);
void   xc_func_set_ext_params_name(xc_func_type *p, const char *name, double par);
double xc_func_get_ext_params_name(const xc_func_type *p, const char *name);
double xc_func_get_ext_params_value(const xc_func_type *p, int number);

/* LDA evaluation */
void xc_lda_exc(const xc_func_type *p, size_t np, const double *rho, double *zk);
void xc_lda_vxc(const xc_func_type *p, size_t np, const double *rho, double *vrho);
void xc_lda_exc_vxc(const xc_func_type *p, size_t np, const double *rho,
                    double *zk, double *vrho);
void xc_lda_fxc(const xc_func_type *p, size_t np, const double *rho, double *v2rho2);
void xc_lda_kxc(const xc_func_type *p, size_t np, const double *rho, double *v3rho3);
void xc_lda_lxc(const xc_func_type *p, size_t np, const double *rho, double *v4rho4);

/* GGA evaluation */
void xc_gga_exc(const xc_func_type *p, size_t np, const double *rho,
                const double *sigma, double *zk);
void xc_gga_vxc(const xc_func_type *p, size_t np, const double *rho,
                const double *sigma, double *vrho, double *vsigma);
void xc_gga_exc_vxc(const xc_func_type *p, size_t np, const double *rho,
                    const double *sigma, double *zk, double *vrho, double *vsigma);
void xc_gga_fxc(const xc_func_type *p, size_t np, const double *rho,
                const double *sigma, double *v2rho2, double *v2rhosigma,
                double *v2sigma2);
void xc_gga_kxc(const xc_func_type *p, size_t np, const double *rho,
                const double *sigma, double *v3rho3, double *v3rho2sigma,
                double *v3rhosigma2, double *v3sigma3);
void xc_gga_lxc(const xc_func_type *p, size_t np, const double *rho,
                const double *sigma, double *v4rho4, double *v4rho3sigma,
                double *v4rho2sigma2, double *v4rhosigma3, double *v4sigma4);

/* meta-GGA evaluation */
void xc_mgga_exc(const xc_func_type *p, size_t np, const double *rho,
                 const double *sigma, const double *lapl, const double *tau,
                 double *zk);
void xc_mgga_vxc(const xc_func_type *p, size_t np, const double *rho,
                 const double *sigma, const double *lapl, const double *tau,
                 double *vrho, double *vsigma, double *vlapl, double *vtau);
void xc_mgga_exc_vxc(const xc_func_type *p, size_t np, const double *rho,
                     const double *sigma, const double *lapl, const double *tau,
                     double *zk, double *vrho, double *vsigma, double *vlapl,
                     double *vtau);
void xc_mgga_fxc(const xc_func_type *p, size_t np, const double *rho,
                 const double *sigma, const double *lapl, const double *tau,
                 double *v2rho2, double *v2rhosigma, double *v2rholapl,
                 double *v2rhotau, double *v2sigma2, double *v2sigmalapl,
                 double *v2sigmatau, double *v2lapl2, double *v2lapltau,
                 double *v2tau2);
void xc_mgga_kxc(const xc_func_type *p, size_t np, const double *rho,
                 const double *sigma, const double *lapl, const double *tau,
                 double *v3rho3, double *v3rho2sigma, double *v3rho2lapl,
                 double *v3rho2tau, double *v3rhosigma2, double *v3rhosigmalapl,
                 double *v3rhosigmatau, double *v3rholapl2, double *v3rholapltau,
                 double *v3rhotau2, double *v3sigma3, double *v3sigma2lapl,
                 double *v3sigma2tau, double *v3sigmalapl2, double *v3sigmalapltau,
                 double *v3sigmatau2, double *v3lapl3, double *v3lapl2tau,
                 double *v3lapltau2, double *v3tau3);
void xc_mgga_lxc(const xc_func_type *p, size_t np, const double *rho,
                 const double *sigma, const double *lapl, const double *tau,
                 double *v4rho4, double *v4rho3sigma, double *v4rho3lapl,
                 double *v4rho3tau, double *v4rho2sigma2, double *v4rho2sigmalapl,
                 double *v4rho2sigmatau, double *v4rho2lapl2, double *v4rho2lapltau,
                 double *v4rho2tau2, double *v4rhosigma3, double *v4rhosigma2lapl,
                 double *v4rhosigma2tau, double *v4rhosigmalapl2, double *v4rhosigmalapltau,
                 double *v4rhosigmatau2, double *v4rholapl3, double *v4rholapl2tau,
                 double *v4rholapltau2, double *v4rhotau3, double *v4sigma4,
                 double *v4sigma3lapl, double *v4sigma3tau, double *v4sigma2lapl2,
                 double *v4sigma2lapltau, double *v4sigma2tau2, double *v4sigmalapl3,
                 double *v4sigmalapl2tau, double *v4sigmalapltau2, double *v4sigmatau3,
                 double *v4lapl4, double *v4lapl3tau, double *v4lapl2tau2,
                 double *v4lapltau3, double *v4tau4);

/* Metadata & hybrid/NLC queries */
int    xc_functional_get_number(const char *name);
char  *xc_functional_get_name(int number);
void   xc_free_name(char *ptr);
int    xc_family_from_id(int id, int *family, int *number);
double xc_hyb_exx_coef(const xc_func_type *p);
void   xc_hyb_cam_coef(const xc_func_type *p, double *omega, double *alpha, double *beta);
void   xc_nlc_coef(const xc_func_type *p, double *nlc_b, double *nlc_c);
int    xc_num_aux_funcs(const xc_func_type *p);
void   xc_aux_func_ids(const xc_func_type *p, int *ids);
void   xc_aux_func_weights(const xc_func_type *p, double *weights);
void   xc_version(int *major, int *minor, int *micro);
const char *xc_version_string(void);

#ifdef __cplusplus
}
#endif

#endif /* RUSTXC_XC_H */
