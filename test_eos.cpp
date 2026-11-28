//
// Created by user on 27.11.2026.
//
#include "eos.h"
#include "test_framework.h"

// ============================================================
// ТЕСТЫ ИДЕАЛЬНОГО ГАЗА
// ============================================================
void test_ideal_gas_pressure() {
    test_start("Идеальный газ: давление");

    EosParams params = {EOS_IDEAL_GAS, 1.4, 0, 0, 0, 0, NULL, NULL, NULL, 0, 0};

    double rho = 1.0, e = 2.5e5;
    double p = eos_pressure(&params, rho, e);
    double expected = 0.4 * 1.0 * 2.5e5;  // (gamma-1)*rho*e = 1e5

    if (fabs(p - expected) / expected < 1e-10) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "p = %.2e Па (ожидалось %.2e)", p, expected);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "p = %.2e, ожидалось %.2e", p, expected);
        tests[test_count].passed = 0;
    }
    test_end();
}


void test_ideal_gas_sound_speed() {
    test_start("Идеальный газ: скорость звука");

    EosParams params = {EOS_IDEAL_GAS, 1.4, 0, 0, 0, 0, NULL, NULL, NULL, 0, 0};

    double rho = 1.225, e = 2.5e5;
    double p = eos_pressure(&params, rho, e);  // = 1.225e5
    double c = eos_sound_speed(&params, rho, e);
    double expected = sqrt(1.4 * p / rho);  // = 374.17 м/с

    if (fabs(c - expected) / expected < 1e-10) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "c = %.2f м/с (ожидалось %.2f)", c, expected);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "c = %.2f, ожидалось %.2f", c, expected);
        tests[test_count].passed = 0;
    }
    test_end();
}
void test_ideal_gas_positive_definite() {
    test_start("Идеальный газ: положительная определённость");

    EosParams params = {EOS_IDEAL_GAS, 1.4, 0, 0, 0, 0, NULL, NULL, NULL, 0, 0};

    // При положительных rho и e давление и скорость звука должны быть положительными
    double p = eos_pressure(&params, 1.0, 1.0);
    double c = eos_sound_speed(&params, 1.0, 1.0);

    if (p > 0 && c > 0) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "p = %.2e > 0, c = %.2f > 0", p, c);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Нарушена положительная определённость: p=%.2e, c=%.2f", p, c);
        tests[test_count].passed = 0;
    }
    test_end();
}

// ============================================================
// ТЕСТЫ МИ-ГРЮНАЙЗЕНА
// ============================================================
void test_mie_gruneisen_pressure() {
    test_start("Ми-Грюнайзена: давление при стандартных условиях");

    EosParams params = {EOS_MIE_GRUNEISEN, 1.4, 2700, 5350, 1.3, 2.0, NULL, NULL, NULL, 0, 0};
    // Алюминий: rho0=2700, c0=5350, s=1.3, Gamma0=2.0

    double rho = 2700, e = 0;
    double p = eos_pressure(&params, rho, e);

    // При rho=rho0 и e=0 давление должно быть 0
    if (fabs(p) < 1.0) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "p = %.2e Па (ожидалось ~0)", p);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "p = %.2e, ожидалось ~0", p);
        tests[test_count].passed = 0;
    }
    test_end();
}

void test_mie_gruneisen_sound_speed() {
    test_start("Ми-Грюнайзена: скорость звука при стандартных условиях");

    EosParams params = {EOS_MIE_GRUNEISEN, 1.4, 2700, 5350, 1.3, 2.0, NULL, NULL, NULL, 0, 0};

    double rho = 2700, e = 0;
    double c = eos_sound_speed(&params, rho, e);

    // При rho=rho0 скорость звука должна быть близка к c0
    if (fabs(c - 5350) / 5350 < 0.01) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "c = %.2f м/с (ожидалось ~5350)", c);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "c = %.2f, ожидалось ~5350", c);
        tests[test_count].passed = 0;
    }
    test_end();
}

void test_mie_gruneisen_compression() {
    test_start("Ми-Грюнайзена: давление при сжатии");

    EosParams params = {EOS_MIE_GRUNEISEN, 1.4, 2700, 5350, 1.3, 2.0, NULL, NULL, NULL, 0, 0};

    double rho = 2700 * 1.1;  // сжатие на 10%
    double e = 0;
    double p = eos_pressure(&params, rho, e);

    // При сжатии давление должно быть положительным и большим
    if (p > 1e9) {  // > 1 ГПа
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "p = %.2e Па при сжатии 10%%", p);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "p = %.2e, ожидалось > 1e9", p);
        tests[test_count].passed = 0;
    }
    test_end();
}

// ============================================================
// ТЕСТЫ ТАБЛИЧНОГО EOS
// ============================================================
void test_tabular_interpolation() {
    test_start("Табличный EOS: билинейная интерполяция");

    // Создаём простую таблицу для идеального газа: p = (gamma-1)*rho*e
    int N_rho = 3, N_e = 3;
    double rho[] = {1.0, 2.0, 3.0};
    double e[] = {1e5, 2e5, 3e5};
    double p_data[3][3] = {
            {0.4e5, 0.8e5, 1.2e5},
            {0.8e5, 1.6e5, 2.4e5},
            {1.2e5, 2.4e5, 3.6e5}
    };
    const double* p_ptr[3] = {p_data[0], p_data[1], p_data[2]};

    EosParams params = eos_tabular_create(rho, e, p_ptr, N_rho, N_e);

    // Интерполяция в точке (1.5, 1.5e5) — середина
    double p = eos_pressure(&params, 1.5, 1.5e5);
    double expected = 0.4 * 1.5 * 1.5e5;  // = 0.9e5

    if (fabs(p - expected) / expected < 0.01) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "p = %.2e (ожидалось %.2e)", p, expected);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "p = %.2e, ожидалось %.2e", p, expected);
        tests[test_count].passed = 0;
    }

    eos_tabular_free(&params);
    test_end();
}


void test_tabular_sound_speed() {
    test_start("Табличный EOS: скорость звука");

    int N_rho = 5, N_e = 5;
    double rho[] = {1.0, 1.5, 2.0, 2.5, 3.0};
    double e[] = {1e5, 1.5e5, 2e5, 2.5e5, 3e5};
    double p_data[5][5];

    for (int i = 0; i < N_rho; i++) {
        for (int j = 0; j < N_e; j++) {
            p_data[i][j] = 0.4 * rho[i] * e[j];
        }
    }
    const double* p_ptr[5] = {p_data[0], p_data[1], p_data[2], p_data[3], p_data[4]};

    EosParams params = eos_tabular_create(rho, e, p_ptr, N_rho, N_e);

    double c = eos_sound_speed(&params, 2.0, 2e5);
    // Для p = 0.4*rho*e: dp/drho = 0.4*e = 0.4*2e5 = 8e4
    double expected = sqrt(0.4 * 2e5);  // = 282.84 м/с

    if (fabs(c - expected) / expected < 0.01) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "c = %.2f м/с (ожидалось %.2f)", c, expected);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "c = %.2f, ожидалось %.2f", c, expected);
        tests[test_count].passed = 0;
    }

    eos_tabular_free(&params);
    test_end();
}
// ============================================================
// ЗАПУСК ВСЕХ ТЕСТОВ EOS
// ============================================================
void run_eos_tests() {
    test_ideal_gas_pressure();
    test_ideal_gas_sound_speed();
    test_ideal_gas_positive_definite();
    test_mie_gruneisen_pressure();
    test_mie_gruneisen_sound_speed();
    test_mie_gruneisen_compression();
    test_tabular_interpolation();
    test_tabular_sound_speed();
}

void print_eos_test_results(FILE* f) {
    fprintf(f, "\n========================================\n");
    fprintf(f, "РЕЗУЛЬТАТЫ ТЕСТОВ EOS\n");
    fprintf(f, "========================================\n\n");

    int passed = 0, failed = 0;
    for (int i = 0; i < test_count; i++) {
        const char* status = tests[i].passed ? "PASS" : "FAIL";
        fprintf(f, "[%s] %s\n", status, tests[i].name);
        fprintf(f, "  %s\n\n", tests[i].message);
        if (tests[i].passed) passed++; else failed++;
    }

    fprintf(f, "========================================\n");
    fprintf(f, "ИТОГО: %d тестов EOS, %d пройдено, %d провалено\n",
            test_count, passed, failed);
    fprintf(f, "========================================\n");
}
