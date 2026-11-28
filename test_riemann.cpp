//
// Created by user on 27.11.2026.
//
#include "riemann.h"
#include "test_framework.h"

// ============================================================
// ТЕСТЫ АКУСТИЧЕСКОГО ПРИБЛИЖЕНИЯ
// ============================================================
void test_acoustic_symmetric() {
    test_start("Акустический: симметричная задача (uL=-uR, pL=pR)");

    double rho = 1.0, p = 1.0, c = 1.0;
    double uL = 1.0, uR = -1.0;

    RiemannResult res = riemann_acoustic(rho, p, uL, c, rho, p, uR, c);

    // По симметрии: u* = 0, p* = p + rho*c*|u|
    double expected_p = p + rho * c * fabs(uL);  // = 2.0
    double expected_u = 0.0;

    if (fabs(res.p_star - expected_p) < 1e-10 && fabs(res.u_star) < 1e-10) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "p* = %.6f (ожид. %.6f), u* = %.6f (ожид. 0)",
                 res.p_star, expected_p, res.u_star);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "p* = %.6f (ожид. %.6f), u* = %.6f (ожид. 0)",
                 res.p_star, expected_p, res.u_star);
        tests[test_count].passed = 0;
    }
    test_end();
}

void test_acoustic_equal_states() {
    test_start("Акустический: одинаковые состояния слева и справа");

    double rho = 1.0, p = 1.0, u = 0.5, c = 1.0;
    RiemannResult res = riemann_acoustic(rho, p, u, c, rho, p, u, c);

    // Должно вернуть исходные значения
    if (fabs(res.p_star - p) < 1e-10 && fabs(res.u_star - u) < 1e-10) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "p* = %.6f = p, u* = %.6f = u", res.p_star, res.u_star);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "p* = %.6f (ожид. %.6f), u* = %.6f (ожид. %.6f)",
                 res.p_star, p, res.u_star, u);
        tests[test_count].passed = 0;
    }
    test_end();
}

void test_acoustic_high_impedance_ratio() {
    test_start("Акустический: большой разрыв импедансов (вода/воздух)");

    // Вода: rho=1000, c=1500; Воздух: rho=1, c=340
    double rhoL = 1000, pL = 1e9, uL = 0, cL = 1500;
    double rhoR = 1, pR = 1e5, uR = 0, cR = 340;

    RiemannResult res = riemann_acoustic(rhoL, pL, uL, cL, rhoR, pR, uR, cR);

    // p* должно быть близко к pL (жёсткий материал диктует давление)
    // p* ≈ (ZL*pR + ZR*pL)/(ZL+ZR) ≈ pL (т.к. ZL >> ZR)
    double ZL = rhoL * cL;
    double ZR = rhoR * cR;
    double expected_p = (ZL * pR + ZR * pL) / (ZL + ZR);

    if (fabs(res.p_star - expected_p) / expected_p < 1e-10) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "p* = %.4e (ожид. %.4e), ZL/ZR = %.0f",
                 res.p_star, expected_p, ZL/ZR);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "p* = %.4e (ожид. %.4e)", res.p_star, expected_p);
        tests[test_count].passed = 0;
    }
    test_end();
}

// ============================================================
// ТЕСТЫ HLLC
// ============================================================

void test_hllc_sod() {
    test_start("HLLC: задача Сот (TRRS-оценка)");

    double gamma = 1.4;
    double rhoL = 1.0, pL = 1.0, uL = 0.0;
    double rhoR = 0.125, pR = 0.1, uR = 0.0;
    double cL = sqrt(gamma * pL / rhoL);
    double cR = sqrt(gamma * pR / rhoR);

    RiemannResult res = riemann_hllc(rhoL, pL, uL, cL, gamma,
                                     rhoR, pR, uR, cR, gamma);

    // TRRS даёт ошибку ~1%
    double expected_p = 0.30313;
    double expected_u = 0.92745;

    if (fabs(res.p_star - expected_p) / expected_p < 0.02 &&
        fabs(res.u_star - expected_u) / expected_u < 0.02) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "p* = %.5f (ожид. %.5f, err=%.2f%%), u* = %.5f (ожид. %.5f, err=%.2f%%)",
                 res.p_star, expected_p, fabs(res.p_star - expected_p) / expected_p * 100,
                 res.u_star, expected_u, fabs(res.u_star - expected_u) / expected_u * 100);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "p* = %.5f (ожид. %.5f), u* = %.5f (ожид. %.5f)",
                 res.p_star, expected_p, res.u_star, expected_u);
        tests[test_count].passed = 0;
    }
    test_end();
}

void test_hllc_exact_agreement() {
    test_start("HLLC vs точный решатель: согласие на задаче Сот");

    double gamma = 1.4;
    double rhoL = 1.0, pL = 1.0, uL = 0.0;
    double rhoR = 0.125, pR = 0.1, uR = 0.0;
    double cL = sqrt(gamma * pL / rhoL);
    double cR = sqrt(gamma * pR / rhoR);

    RiemannResult hllc = riemann_hllc(rhoL, pL, uL, cL, gamma,
                                      rhoR, pR, uR, cR, gamma);
    RiemannResult exact = riemann_exact(rhoL, pL, uL, cL, gamma,
                                        rhoR, pR, uR, cR, gamma);

    // TRRS должен дать ошибку < 2%
    double err_p = fabs(hllc.p_star - exact.p_star) / exact.p_star;
    double err_u = fabs(hllc.u_star - exact.u_star) / fabs(exact.u_star);

    if (err_p < 0.02 && err_u < 0.02) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "HLLC: p*=%.5f, u*=%.5f | Exact: p*=%.5f, u*=%.5f | err_p=%.2f%%, err_u=%.2f%%",
                 hllc.p_star, hllc.u_star, exact.p_star, exact.u_star,
                 err_p * 100, err_u * 100);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Превышена допустимая ошибка: err_p=%.2f%%, err_u=%.2f%%",
                 err_p * 100, err_u * 100);
        tests[test_count].passed = 0;
    }
    test_end();
}
void test_hllc_strong_shock() {
    test_start("HLLC: сильная ударная волна (pL/pR = 1000)");

    double gamma = 1.4;
    double rhoL = 1.0, pL = 1000.0, uL = 0.0;
    double rhoR = 1.0, pR = 1.0, uR = 0.0;
    double cL = sqrt(gamma * pL / rhoL);
    double cR = sqrt(gamma * pR / rhoR);

    RiemannResult res = riemann_hllc(rhoL, pL, uL, cL, gamma,
                                     rhoR, pR, uR, cR, gamma);

    // p* должно быть между pR и pL, u* > 0 (ударная движется вправо)
    if (res.p_star > pR && res.p_star < pL && res.u_star > 0) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "p* = %.4f (между %.1f и %.1f), u* = %.4f > 0",
                 res.p_star, pR, pL, res.u_star);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Нефизичный результат: p*=%.4f, u*=%.4f", res.p_star, res.u_star);
        tests[test_count].passed = 0;
    }
    test_end();
}

void test_hllc_vacuum_limit() {
    test_start("HLLC: предел вакуума (pR → 0)");

    double gamma = 1.4;
    double rhoL = 1.0, pL = 1.0, uL = 0.0;
    double rhoR = 1e-6, pR = 1e-10, uR = 0.0;
    double cL = sqrt(gamma * pL / rhoL);
    double cR = sqrt(gamma * pR / rhoR);

    RiemannResult res = riemann_hllc(rhoL, pL, uL, cL, gamma,
                                     rhoR, pR, uR, cR, gamma);

    // p* должно быть положительным и малым
    if (res.p_star > 0 && res.p_star < pL) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "p* = %.4e > 0, u* = %.4f", res.p_star, res.u_star);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Нефизичный результат: p*=%.4e", res.p_star);
        tests[test_count].passed = 0;
    }
    test_end();
}

// ============================================================
// ТЕСТЫ ТОЧНОГО РЕШАТЕЛЯ
// ============================================================
void test_exact_sod() {
    test_start("Точный решатель: задача Сот");

    double gamma = 1.4;
    double rhoL = 1.0, pL = 1.0, uL = 0.0;
    double rhoR = 0.125, pR = 0.1, uR = 0.0;
    double cL = sqrt(gamma * pL / rhoL);
    double cR = sqrt(gamma * pR / rhoR);

    RiemannResult res = riemann_exact(rhoL, pL, uL, cL, gamma,
                                      rhoR, pR, uR, cR, gamma);

    // Точные значения (из литературы): p* = 0.30313, u* = 0.92745
    double expected_p = 0.30313;
    double expected_u = 0.92745;

    if (fabs(res.p_star - expected_p) / expected_p < 1e-4 &&
        fabs(res.u_star - expected_u) / expected_u < 1e-4) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "p* = %.6f (ожид. %.5f), u* = %.6f (ожид. %.5f)",
                 res.p_star, expected_p, res.u_star, expected_u);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "p* = %.6f (ожид. %.5f), u* = %.6f (ожид. %.5f)",
                 res.p_star, expected_p, res.u_star, expected_u);
        tests[test_count].passed = 0;
    }
    test_end();
}

// ============================================================
// ЗАПУСК ВСЕХ ТЕСТОВ РИМАНА
// ============================================================
void run_riemann_tests() {
    test_acoustic_symmetric();
    test_acoustic_equal_states();
    test_acoustic_high_impedance_ratio();
    test_hllc_sod();
    test_hllc_exact_agreement();
    test_hllc_strong_shock();
    test_hllc_vacuum_limit();
    test_exact_sod();
}

void print_riemann_test_results(FILE* f) {
    print_test_results(f, "РЕЗУЛЬТАТЫ ТЕСТОВ РЕШАТЕЛЯ РИМАНА");
}
