//
// Created by user on 28.11.2026.
//

#ifndef MIXED_CELL_H
#define MIXED_CELL_H

#include "lagrange.h"
#include "eos.h"

// ============================================================
// СОСТОЯНИЕ МАТЕРИАЛА В ЯЧЕЙКЕ
// ============================================================
typedef struct {
    double mass;        // постоянна на лагранжевом этапе
    double volume;
    double density;
    double energy;      // удельная внутренняя
    double pressure;
    double sound_speed;
    double vol_frac;
} MaterialState;

// ============================================================
// СМЕШАННАЯ ЯЧЕЙКА
// ============================================================
typedef struct {
    Hexahedron hex;
    Vec3 velocities[NUM_NODES];

    MaterialState mat[2];
    Vec3 interface_normal;   // должна быть нормализована
    double interface_dist;   // от центра ячейки вдоль нормали

    double volume;
    double dt;
    Vec3 center;
} MixedCell;

// ============================================================
// РЕЗУЛЬТАТ ИНТЕРПОЛЯЦИИ СКОРОСТЕЙ
// ============================================================
typedef struct {
    Vec3 u_A, u_B;
    double u_A_n, u_B_n;     // нормальные проекции (для Римана)
    double u_A_tau, u_B_tau; // касательные (для отладки)
    Vec3 centroid_A, centroid_B;
    double S_int;            // площадь сечения
    double grad[3][3];       // полный градиент скорости
} MaterialVelocityResult;

// ============================================================
// ЭТАП 1: интерполяция скоростей материалов
// ============================================================
void compute_material_velocity_projections(const MixedCell* cell,
                                           MaterialVelocityResult* out);

// Инициализация ячейки единичным кубом с двумя материалами
void mixed_cell_init_unit_cube(MixedCell* cell);
// ============================================================
// РЕЗУЛЬТАТ ОБНОВЛЕНИЯ УЗЛОВ
// ============================================================
typedef struct {
    Vec3 forces[NUM_NODES];      // силы на узлы от ячейки
    Vec3 new_velocities[NUM_NODES]; // новые скорости
    Vec3 new_coords[NUM_NODES];  // новые координаты
    double new_volume;           // новый объём ячейки
    double delta_volume;         // изменение объёма ячейки
} NodeUpdateResult;

// ============================================================
// ЭТАП 2: обновление узловых скоростей и координат
// ============================================================
void compute_node_forces(const MixedCell* cell, double p_star,
                         Vec3 forces[NUM_NODES]);

void update_node_velocities_and_coords(MixedCell* cell,
                                       const Vec3 forces[NUM_NODES],
                                       double dt, double node_mass,
                                       NodeUpdateResult* out);
// ============================================================
// РЕЗУЛЬТАТ ТЕРМОДИНАМИЧЕСКОГО ОБНОВЛЕНИЯ
// ============================================================
typedef struct {
    double delta_V_A;
    double delta_V_B;
    double V_A_new;
    double V_B_new;
    double rho_A_new;
    double rho_B_new;
    double e_A_new;
    double e_B_new;
    double work_A;
    double work_B;
} ThermoUpdateResult;

// ============================================================
// ЭТАП 3: термодинамическое замыкание
// ============================================================
void update_material_thermodynamics(MixedCell* cell,
                                    double p_star, double u_star,
                                    double S_int, double delta_V_cell,
                                    ThermoUpdateResult* out);

// Тип решателя Римана
typedef enum {
    RIEMANN_ACOUSTIC = 0,
    RIEMANN_HLLC = 1
} RiemannSolverType;

// ============================================================
// ЭТАП 4: Полный лагранжев шаг для одной смешанной ячейки
// ============================================================
void lagrange_step_full(MixedCell* cell, double dt, RiemannSolverType solver);
#endif // MIXED_CELL_H
