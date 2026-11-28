//
// Created by user on 28.11.2026.
//
#include "mixed_cell.h"

void mixed_cell_init_unit_cube(MixedCell* cell) {
    hex_init(&cell->hex);
    double h = 1.0;
    cell->hex.coords[0] = (Vec3){0,0,0}; cell->hex.coords[1] = (Vec3){h,0,0};
    cell->hex.coords[2] = (Vec3){h,h,0}; cell->hex.coords[3] = (Vec3){0,h,0};
    cell->hex.coords[4] = (Vec3){0,0,h}; cell->hex.coords[5] = (Vec3){h,0,h};
    cell->hex.coords[6] = (Vec3){h,h,h}; cell->hex.coords[7] = (Vec3){0,h,h};

    for (int i = 0; i < NUM_NODES; i++) {
        cell->velocities[i] = (Vec3){0,0,0};
    }

    cell->mat[0] = (MaterialState){0.5, 0.5, 1.0, 2.5e5, 0, 0, 0.5};
    cell->mat[1] = (MaterialState){0.5, 0.5, 1.0, 2.5e5, 0, 0, 0.5};

    cell->interface_normal = (Vec3){1, 0, 0};
    cell->interface_dist = 0.0;

    cell->volume = hex_volume(&cell->hex);
    cell->center = hex_center(&cell->hex);
}

void compute_material_velocity_projections(const MixedCell* cell,
                                           MaterialVelocityResult* out) {
    // 1. Геометрия границы
    IntersectionResult inter = intersect_hex_plane(&cell->hex,
                                                   cell->interface_normal,
                                                   cell->interface_dist);
    out->S_int = compute_interface_area(inter.points, inter.count,
                                        cell->interface_normal);

    // 2. Центроиды материалов
    SplitResult split = split_hexahedron(&cell->hex, cell->interface_normal,
                                         cell->interface_dist, &inter);
    out->centroid_A = split.centroid_A;
    out->centroid_B = split.centroid_B;

    // 3. Средняя скорость ячейки
    Vec3 u_cell = {0, 0, 0};
    for (int i = 0; i < NUM_NODES; i++) {
        u_cell = vec3_add(u_cell, cell->velocities[i]);
    }
    u_cell = vec3_scale(u_cell, 1.0 / NUM_NODES);

    // 4. Полный градиент скорости (НЕ D!)
    compute_velocity_gradient(&cell->hex, cell->velocities, out->grad);

    // 5. Интерполяция в центроиды
    compute_material_velocities(u_cell, out->grad, cell->center,
                                out->centroid_A, out->centroid_B,
                                &out->u_A, &out->u_B);

    // 6. Проекция на нормаль и касательную
    Vec3 n = cell->interface_normal;
    out->u_A_n = vec3_dot(out->u_A, n);
    out->u_B_n = vec3_dot(out->u_B, n);

    // Касательный вектор в 3D не однозначен — берём любой перпендикуляр
    Vec3 tau = vec3_normalize(vec3_cross(n, (Vec3){0, 0, 1}));
    if (vec3_norm(tau) < 1e-12) {
        tau = vec3_normalize(vec3_cross(n, (Vec3){0, 1, 0}));
    }
    out->u_A_tau = vec3_dot(out->u_A, tau);
    out->u_B_tau = vec3_dot(out->u_B, tau);
}


void compute_node_forces(const MixedCell* cell, double p_star,
                         Vec3 forces[NUM_NODES]) {
    for (int i = 0; i < NUM_NODES; i++) {
        forces[i] = (Vec3){0, 0, 0};
    }

    for (int f = 0; f < NUM_FACES; f++) {
        Vec3 d1 = vec3_sub(cell->hex.coords[cell->hex.faces[f][2]],
                           cell->hex.coords[cell->hex.faces[f][0]]);
        Vec3 d2 = vec3_sub(cell->hex.coords[cell->hex.faces[f][3]],
                           cell->hex.coords[cell->hex.faces[f][1]]);
        Vec3 S = vec3_scale(vec3_cross(d1, d2), 0.5);

        // ИСПРАВЛЕНИЕ: убираем минус, т.к. нормали направлены внутрь
        Vec3 F_face = vec3_scale(S, p_star);  // было: vec3_scale(S, -p_star)
        Vec3 F_node = vec3_scale(F_face, 0.25);

        for (int i = 0; i < 4; i++) {
            int node_idx = cell->hex.faces[f][i];
            forces[node_idx] = vec3_add(forces[node_idx], F_node);
        }
    }
}
void update_node_velocities_and_coords(MixedCell* cell,
                                       const Vec3 forces[NUM_NODES],
                                       double dt, double node_mass,
                                       NodeUpdateResult* out) {
    // Копируем старые координаты для вычисления нового объёма
    Hexahedron old_hex = cell->hex;

    // Обновляем скорости и координаты
    for (int i = 0; i < NUM_NODES; i++) {
        out->forces[i] = forces[i];

        // u_new = u_old + F/m * dt
        Vec3 acc = vec3_scale(forces[i], 1.0 / node_mass);
        out->new_velocities[i] = vec3_add(cell->velocities[i], vec3_scale(acc, dt));

        // x_new = x_old + u_new * dt (симплектический Эйлер)
        out->new_coords[i] = vec3_add(cell->hex.coords[i],
                                      vec3_scale(out->new_velocities[i], dt));
    }

    // Вычисляем новый объём
    Hexahedron new_hex = cell->hex;
    for (int i = 0; i < NUM_NODES; i++) {
        new_hex.coords[i] = out->new_coords[i];
    }
    out->new_volume = hex_volume(&new_hex);
    out->delta_volume = out->new_volume - cell->volume;
}
void update_material_thermodynamics(MixedCell* cell,
                                    double p_star, double u_star,
                                    double S_int, double delta_V_cell,
                                    ThermoUpdateResult* out) {
    // 1. Изменение объёма материала A (движение границы)
    out->delta_V_A = u_star * S_int * cell->dt; // dt должен быть задан в cell или передан

    // 2. Изменение объёма материала B (баланс полного объёма)
    out->delta_V_B = delta_V_cell - out->delta_V_A;

    // 3. Новые объёмы
    out->V_A_new = cell->mat[0].volume + out->delta_V_A;
    out->V_B_new = cell->mat[1].volume + out->delta_V_B;

    // Клиппинг объёмов (защита от выворачивания)
    double eps_vol = 1e-15;
    if (out->V_A_new < eps_vol) out->V_A_new = eps_vol;
    if (out->V_B_new < eps_vol) out->V_B_new = eps_vol;

    // 4. Работа контактных сил
    out->work_A = -p_star * out->delta_V_A;
    out->work_B = -p_star * out->delta_V_B;

    // 5. Обновление удельной внутренней энергии
    out->e_A_new = cell->mat[0].energy + out->work_A / cell->mat[0].mass;
    out->e_B_new = cell->mat[1].energy + out->work_B / cell->mat[1].mass;

    // Клиппинг энергии (защита от отрицательной температуры)
    if (out->e_A_new < 0) out->e_A_new = 0;
    if (out->e_B_new < 0) out->e_B_new = 0;

    // 6. Обновление плотности
    out->rho_A_new = cell->mat[0].mass / out->V_A_new;
    out->rho_B_new = cell->mat[1].mass / out->V_B_new;
}
#include "riemann.h" // Убедитесь, что этот заголовок подключен

void lagrange_step_full(MixedCell* cell, double dt, RiemannSolverType solver) {
    // --- ЭТАП 1: Геометрия и интерполяция скоростей ---
    MaterialVelocityResult vel_res;
    compute_material_velocity_projections(cell, &vel_res);

    // --- ЭТАП 2 (часть 1): Решение задачи Римана ---
    // Для теста используем параметры идеального газа
    double gamma = 1.4;
    double rhoA = cell->mat[0].density;
    double pA = cell->mat[0].pressure; // Должно быть вычислено через EOS заранее
    double cA = sqrt(gamma * pA / rhoA);

    double rhoB = cell->mat[1].density;
    double pB = cell->mat[1].pressure;
    double cB = sqrt(gamma * pB / rhoB);

    RiemannResult riemann_res;
    if (solver == RIEMANN_HLLC) {
        riemann_res = riemann_hllc(rhoA, pA, vel_res.u_A_n, cA, gamma,
                                   rhoB, pB, vel_res.u_B_n, cB, gamma);
    } else {
        riemann_res = riemann_acoustic(rhoA, pA, vel_res.u_A_n, cA,
                                       rhoB, pB, vel_res.u_B_n, cB);
    }
    double p_star = riemann_res.p_star;
    double u_star = riemann_res.u_star;

    // --- ЭТАП 2 (часть 2): Уравнение движения и движение сетки ---
    Vec3 forces[NUM_NODES];
    compute_node_forces(cell, p_star, forces);

    // Для теста одной ячейки: масса узла = общая масса / 8
    double total_mass = cell->mat[0].mass + cell->mat[1].mass;
    double node_mass = total_mass / NUM_NODES;

    NodeUpdateResult node_res;
    update_node_velocities_and_coords(cell, forces, dt, node_mass, &node_res);

    // Применяем новые координаты к ячейке
    for (int i = 0; i < NUM_NODES; i++) {
        cell->hex.coords[i] = node_res.new_coords[i];
        cell->velocities[i] = node_res.new_velocities[i];
    }
    cell->volume = node_res.new_volume;
    cell->center = hex_center(&cell->hex);

    // --- ЭТАП 3: Термодинамическое замыкание ---
    ThermoUpdateResult thermo_res;
    // Передаём dt в структуру cell для функции обновления (или можно передать явно)
    cell->dt = dt;
    update_material_thermodynamics(cell, p_star, u_star, vel_res.S_int,
                                   node_res.delta_volume, &thermo_res);

    // Применяем новые термодинамические параметры
    cell->mat[0].volume = thermo_res.V_A_new;
    cell->mat[1].volume = thermo_res.V_B_new;
    cell->mat[0].density = thermo_res.rho_A_new;
    cell->mat[1].density = thermo_res.rho_B_new;
    cell->mat[0].energy = thermo_res.e_A_new;
    cell->mat[1].energy = thermo_res.e_B_new;
    cell->mat[0].vol_frac = thermo_res.V_A_new / cell->volume;
    cell->mat[1].vol_frac = thermo_res.V_B_new / cell->volume;
}