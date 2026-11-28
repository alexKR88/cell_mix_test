//
// Created by user on 27.11.2026.
//
#include "eos.h"

// ============================================================
// ИДЕАЛЬНЫЙ ГАЗ
// ============================================================
static double ideal_gas_pressure(double rho, double e, double gamma) {
    return (gamma - 1.0) * rho * e;
}

static double ideal_gas_sound_speed(double rho, double e, double gamma) {
    double p = ideal_gas_pressure(rho, e, gamma);
    if (rho < 1e-15 || p < 0) return 0.0;
    return sqrt(gamma * p / rho);
}

// ============================================================
// МИ-ГРЮНАЙЗЕНА (с линейной ударной адиабатой)
// ============================================================
static double mie_gruneisen_pressure(double rho, double e, const EosParams* p) {
    double mu = rho / p->rho0 - 1.0;

    // Давление на ударной адиабате (Hugoniot)
    // p_H = rho0 * c0^2 * mu * (1 + mu) / (1 - (s-1)*mu)^2  при mu > 0
    // p_H = rho0 * c0^2 * mu                               при mu <= 0
    double pH;
    if (mu > 0) {
        double denom = 1.0 - (p->s - 1.0) * mu;
        if (denom < 1e-10) denom = 1e-10;  // защита от деления на ноль
        pH = p->rho0 * p->c0 * p->c0 * mu * (1.0 + mu) / (denom * denom);
    } else {
        pH = p->rho0 * p->c0 * p->c0 * mu;
    }

    // Параметр Грюнайзена: Gamma = Gamma0 * (rho0/rho)
    double Gamma = p->Gamma0 * (p->rho0 / rho);

    return pH + Gamma * rho * e;
}

static double mie_gruneisen_sound_speed(double rho, double e, const EosParams* p) {
    // Численное дифференцирование: c^2 = dp/drho|_s
    // Приближение: c^2 ≈ dp/drho|_e (при постоянной энергии)
    double drho = rho * 1e-6;
    if (drho < 1e-15) drho = 1e-15;

    double p_plus = mie_gruneisen_pressure(rho + drho, e, p);
    double p_minus = mie_gruneisen_pressure(rho - drho, e, p);
    double dp_drho = (p_plus - p_minus) / (2.0 * drho);

    // Для Mie-Gruneisen: c^2 = dp/drho|_s = dp/drho|_e + (Gamma/rho) * (p - pH)
    // Упрощённо используем dp/drho|_e + коррекцию
    double Gamma = p->Gamma0 * (p->rho0 / rho);
    double pH = mie_gruneisen_pressure(rho, 0.0, p);  // давление при e=0
    double c_squared = dp_drho + (Gamma / rho) * (mie_gruneisen_pressure(rho, e, p) - pH);

    if (c_squared < 0) return 0.0;
    return sqrt(c_squared);
}

// ============================================================
// ТАБЛИЧНЫЙ EOS
// ============================================================
double bilinear_interpolate(const double* x, const double* y, const double** z,
                            int Nx, int Ny, double x_val, double y_val) {
    // Поиск индексов
    int i = 0, j = 0;
    for (i = 0; i < Nx - 1; i++) {
        if (x[i + 1] > x_val) break;
    }
    for (j = 0; j < Ny - 1; j++) {
        if (y[j + 1] > y_val) break;
    }

    // Ограничение индексов
    if (i < 0) i = 0;
    if (i >= Nx - 1) i = Nx - 2;
    if (j < 0) j = 0;
    if (j >= Ny - 1) j = Ny - 2;

    // Нормированные координаты
    double dx = x[i + 1] - x[i];
    double dy = y[j + 1] - y[j];
    if (dx < 1e-15) dx = 1e-15;
    if (dy < 1e-15) dy = 1e-15;

    double tx = (x_val - x[i]) / dx;
    double ty = (y_val - y[j]) / dy;

    // Ограничение [0, 1]
    if (tx < 0) tx = 0; if (tx > 1) tx = 1;
    if (ty < 0) ty = 0; if (ty > 1) ty = 1;

    // Билинейная интерполяция
    double z00 = z[i][j];
    double z10 = z[i + 1][j];
    double z01 = z[i][j + 1];
    double z11 = z[i + 1][j + 1];

    return z00 * (1 - tx) * (1 - ty) +
           z10 * tx * (1 - ty) +
           z01 * (1 - tx) * ty +
           z11 * tx * ty;
}

static double tabular_pressure(double rho, double e, const EosParams* p) {
    return bilinear_interpolate(p->rho_table, p->e_table, (const double**)p->p_table,
                                p->N_rho, p->N_e, rho, e);
}

static double tabular_sound_speed(double rho, double e, const EosParams* p) {
    // Численное дифференцирование: c^2 = dp/drho|_e
    double drho = rho * 1e-6;
    if (drho < 1e-15) drho = 1e-15;

    double p_plus = tabular_pressure(rho + drho, e, p);
    double p_minus = tabular_pressure(rho - drho, e, p);
    double dp_drho = (p_plus - p_minus) / (2.0 * drho);

    if (dp_drho < 0) return 0.0;
    return sqrt(dp_drho);
}

// ============================================================
// ОБЩИЙ ИНТЕРФЕЙС
// ============================================================
double eos_pressure(const EosParams* params, double rho, double e) {
    if (rho < 1e-15) return 0.0;

    switch (params->type) {
        case EOS_IDEAL_GAS:
            return ideal_gas_pressure(rho, e, params->gamma);
        case EOS_MIE_GRUNEISEN:
            return mie_gruneisen_pressure(rho, e, params);
        case EOS_TABULAR:
            return tabular_pressure(rho, e, params);
        default:
            return 0.0;
    }
}

double eos_sound_speed(const EosParams* params, double rho, double e) {
    if (rho < 1e-15) return 0.0;

    switch (params->type) {
        case EOS_IDEAL_GAS:
            return ideal_gas_sound_speed(rho, e, params->gamma);
        case EOS_MIE_GRUNEISEN:
            return mie_gruneisen_sound_speed(rho, e, params);
        case EOS_TABULAR:
            return tabular_sound_speed(rho, e, params);
        default:
            return 0.0;
    }
}

void eos_pressure_and_sound_speed(const EosParams* params, double rho, double e,
                                  double* p, double* c) {
    *p = eos_pressure(params, rho, e);
    *c = eos_sound_speed(params, rho, e);
}

// ============================================================
// РАБОТА С ТАБЛИЧНЫМ EOS
// ============================================================
EosParams eos_tabular_create(const double* rho, const double* e, const double** p,
                             int N_rho, int N_e) {
    EosParams params;
    memset(&params, 0, sizeof(EosParams));
    params.type = EOS_TABULAR;
    params.N_rho = N_rho;
    params.N_e = N_e;

    // Копируем массивы
    params.rho_table = (double*)malloc(N_rho * sizeof(double));
    params.e_table = (double*)malloc(N_e * sizeof(double));
    params.p_table = (double**)malloc(N_rho * sizeof(double*));

    memcpy(params.rho_table, rho, N_rho * sizeof(double));
    memcpy(params.e_table, e, N_e * sizeof(double));

    for (int i = 0; i < N_rho; i++) {
        params.p_table[i] = (double*)malloc(N_e * sizeof(double));
        memcpy(params.p_table[i], p[i], N_e * sizeof(double));
    }

    return params;
}

void eos_tabular_free(EosParams* params) {
    if (params->rho_table) free(params->rho_table);
    if (params->e_table) free(params->e_table);
    if (params->p_table) {
        for (int i = 0; i < params->N_rho; i++) {
            if (params->p_table[i]) free(params->p_table[i]);
        }
        free(params->p_table);
    }
    params->rho_table = NULL;
    params->e_table = NULL;
    params->p_table = NULL;
}