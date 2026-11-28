//
// Created by user on 27.11.2026.
//
#include "riemann.h"

// ============================================================
// АКУСТИЧЕСКОЕ ПРИБЛИЖЕНИЕ
// ============================================================
RiemannResult riemann_acoustic(double rhoL, double pL, double uL, double cL,
                               double rhoR, double pR, double uR, double cR) {
    RiemannResult res;

    double ZL = rhoL * cL;
    double ZR = rhoR * cR;
    double Zsum = ZL + ZR;

    if (Zsum < 1e-15) {
        res.p_star = 0.5 * (pL + pR);
        res.u_star = 0.5 * (uL + uR);
        return res;
    }

    res.p_star = (ZL * pR + ZR * pL + ZL * ZR * (uL - uR)) / Zsum;
    res.u_star = (ZL * uR + ZR * uL + (pL - pR)) / Zsum;

    // Защита от отрицательного давления
    if (res.p_star < 1e-10) res.p_star = 1e-10;

    return res;
}

// ============================================================
// HLLC (Davis-оценки волн)
// ============================================================

RiemannResult riemann_hllc(double rhoL, double pL, double uL, double cL, double gammaL,
                           double rhoR, double pR, double uR, double cR, double gammaR) {
    RiemannResult res;

    // TRRS-оценка (Two-Rarefaction Riemann Solver) — Toro, 1999, Eq. 9.30
    // Даёт высокую точность (~1%) без итераций даже для сильных разрывов
    double exp_L = (gammaL - 1.0) / (2.0 * gammaL);
    double exp_R = (gammaR - 1.0) / (2.0 * gammaR);

    double denom = cL * pow(pL, -exp_L) + cR * pow(pR, -exp_R);
    double num = cL + cR - 0.5 * (gammaL - 1.0) * (uR - uL);

    double p_star, u_star;

    if (denom > 1e-15 && num > 0) {
        // TRRS сходится
        p_star = pow(num / denom, 1.0 / exp_L);  // для одинакового gamma
        u_star = uL + (2.0 * cL / (gammaL - 1.0)) * (1.0 - pow(p_star / pL, exp_L));
    } else {
        // Fallback на PVRS если TRRS не сходится (редкий случай)
        double rho_avg = 0.5 * (rhoL + rhoR);
        double c_avg = 0.5 * (cL + cR);
        p_star = 0.5 * (pL + pR) - 0.125 * (uR - uL) * rho_avg * c_avg;
        u_star = 0.5 * (uL + uR) - 0.5 * (pR - pL) / (rho_avg * c_avg);
    }

    if (p_star < 1e-10) p_star = 1e-10;

    // Оценки скоростей внешних волн (Toro, 1994, Eq. 10.59)
    double qL, qR;
    if (p_star <= pL) {
        qL = 1.0;  // разрежение
    } else {
        qL = sqrt(1.0 + (gammaL + 1.0) / (2.0 * gammaL) * (p_star / pL - 1.0));
    }

    if (p_star <= pR) {
        qR = 1.0;  // разрежение
    } else {
        qR = sqrt(1.0 + (gammaR + 1.0) / (2.0 * gammaR) * (p_star / pR - 1.0));
    }

    double S_L = uL - cL * qL;
    double S_R = uR + cR * qR;

    // В гибридном подходе S* берётся из TRRS-оценки (уже вычислено как u_star)
    double S_star = u_star;

    // Проверка баланса импульса (опционально, для устойчивости)
    // p_star = pL + rhoL * (S_L - uL) * (S_star - uL)
    // Если расхождение большое — используем баланс импульса
    double p_star_from_momentum = pL + rhoL * (S_L - uL) * (S_star - uL);
    if (p_star_from_momentum > 0 && fabs(p_star_from_momentum - p_star) / p_star < 0.5) {
        // Берём среднее для устойчивости
        p_star = 0.5 * (p_star + p_star_from_momentum);
    }

    res.p_star = p_star;
    res.u_star = S_star;
    return res;
}
// ============================================================
// ТОЧНЫЙ РЕШАТЕЛЬ (Ньютон, идеальный газ)
// ============================================================

// Функция f_k(p) для левой/правой стороны
static double f_wave(double p, double pk, double ck, double rk, double gamma) {
    if (p > pk) {
        // Ударная волна
        double A = 2.0 / ((gamma + 1.0) * rk);
        double B = (gamma - 1.0) / (gamma + 1.0) * pk;
        return (p - pk) * sqrt(A / (p + B));
    } else {
        // Волна разрежения
        return (2.0 * ck / (gamma - 1.0)) *
               (pow(p / pk, (gamma - 1.0) / (2.0 * gamma)) - 1.0);
    }
}

// Производная f'_k(p)
static double df_wave(double p, double pk, double ck, double rk, double gamma) {
    if (p > pk) {
        double A = 2.0 / ((gamma + 1.0) * rk);
        double B = (gamma - 1.0) / (gamma + 1.0) * pk;
        return sqrt(A / (p + B)) *
               (1.0 - 0.5 * (p - pk) / (p + B));
    } else {
        return (1.0 / (rk * ck)) *
               pow(p / pk, -(gamma + 1.0) / (2.0 * gamma));
    }
}

RiemannResult riemann_exact(double rhoL, double pL, double uL, double cL, double gammaL,
                            double rhoR, double pR, double uR, double cR, double gammaR) {
    RiemannResult res;

    // Начальное приближение — акустическое
    RiemannResult ac = riemann_acoustic(rhoL, pL, uL, cL, rhoR, pR, uR, cR);
    double p_star = ac.p_star;

    // Итерации Ньютона
    for (int iter = 0; iter < 100; iter++) {
        double fL = f_wave(p_star, pL, cL, rhoL, gammaL);
        double fR = f_wave(p_star, pR, cR, rhoR, gammaR);
        double F = fL + fR + (uR - uL);

        double dfL = df_wave(p_star, pL, cL, rhoL, gammaL);
        double dfR = df_wave(p_star, pR, cR, rhoR, gammaR);
        double dF = dfL + dfR;

        if (fabs(dF) < 1e-15) break;

        double dp = -F / dF;
        p_star += dp;

        if (p_star < 1e-10) p_star = 1e-10;
        if (fabs(dp) < 1e-12 * p_star) break;
    }

    // Скорость контакта
    double u_star = 0.5 * (uL + uR) + 0.5 * (f_wave(p_star, pR, cR, rhoR, gammaR) -
                                             f_wave(p_star, pL, cL, rhoL, gammaL));

    res.p_star = p_star;
    res.u_star = u_star;
    return res;
}
