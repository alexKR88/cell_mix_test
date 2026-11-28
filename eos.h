//
// Created by user on 27.11.2026.
//

#ifndef EOS_H
#define EOS_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// ============================================================
// ТИПЫ EOS
// ============================================================
typedef enum {
    EOS_IDEAL_GAS = 0,
    EOS_MIE_GRUNEISEN = 1,
    EOS_TABULAR = 2
} EosType;

// ============================================================
// ПАРАМЕТРЫ EOS
// ============================================================
typedef struct {
    EosType type;

    // Идеальный газ
    double gamma;  // показатель адиабаты

    // Ми-Грюнайзена
    double rho0;   // начальная плотность (кг/м³)
    double c0;     // начальная скорость звука (м/с)
    double s;      // коэффициент наклона ударной адиабаты (u_s = c0 + s*u_p)
    double Gamma0; // параметр Грюнайзена при rho0

    // Табличный EOS
    double* rho_table;   // массив плотностей [N_rho]
    double* e_table;     // массив энергий [N_e]
    double** p_table;    // таблица давлений [N_rho][N_e]
    int N_rho;
    int N_e;
} EosParams;

// ============================================================
// ФУНКЦИИ EOS
// ============================================================

// Давление по плотности и удельной внутренней энергии
double eos_pressure(const EosParams* params, double rho, double e);

// Скорость звука
double eos_sound_speed(const EosParams* params, double rho, double e);

// Полное давление и скорость звука (одним вызовом)
void eos_pressure_and_sound_speed(const EosParams* params, double rho, double e,
                                  double* p, double* c);

// ============================================================
// РАБОТА С ТАБЛИЧНЫМ EOS
// ============================================================

// Создание табличного EOS (копирует данные)
EosParams eos_tabular_create(const double* rho, const double* e, const double** p,
                             int N_rho, int N_e);

// Освобождение памяти табличного EOS
void eos_tabular_free(EosParams* params);

// Билинейная интерполяция
double bilinear_interpolate(const double* x, const double* y, const double** z,
                            int Nx, int Ny, double x_val, double y_val);

#endif // EOS_H