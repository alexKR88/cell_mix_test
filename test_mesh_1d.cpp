//
// test_mesh_1d.cpp — Тесты Модуля 1: Сетка и инициализация (mesh_1d.h/c)
//
// Проверяются: количество узлов, равномерность сетки, объёмы ячеек,
// начальные параметры задачи Сода слева/справа, положение разрыва,
// сохранение массы.
//
#include "mesh_1d.h"
#include "test_framework.h"

// Допуск по умолчанию и более грубый для суммирования many-элементных величин
// (накопление ошибок округления при суммировании 100 ячеек ~ N*eps)
static const double TOL = 1e-12;
static const double TOL_SUM = 1e-10;

// ============================================================
// ТЕСТ 1: количество узлов и ячеек
// ============================================================
void test_mesh_node_counts() {
    test_start("Сетка: количество узлов = n_cells + 1");

    Mesh1D mesh;
    memset(&mesh, 0, sizeof(mesh));
    int rc = mesh_init(&mesh, 100, 0.0, 1.0);
    int ok = (rc == 0) && (mesh.n_nodes == 101) && (mesh.n_cells == 100);

    // Проверка на другой размере сетки
    Mesh1D mesh2;
    memset(&mesh2, 0, sizeof(mesh2));
    rc = mesh_init(&mesh2, 256, 0.0, 1.0);
    ok = ok && (rc == 0) && (mesh2.n_nodes == 257) && (mesh2.n_cells == 256);

    // Некорректные параметры должны возвращать ошибку
    ok = ok && (mesh_init(&mesh2, 0, 0.0, 1.0) == -1);
    ok = ok && (mesh_init(&mesh2, 10, 1.0, 0.0) == -1);

    snprintf(tests[test_count].message, sizeof(tests[test_count].message),
             "n=100: %d узлов/%d ячеек, n=256: %d узлов/%d ячеек",
             mesh.n_nodes, mesh.n_cells, mesh2.n_nodes, mesh2.n_cells);
    if (!ok) tests[test_count].passed = 0;

    mesh_free(&mesh);
    mesh_free(&mesh2);
    test_end();
}

// ============================================================
// ТЕСТ 2: равномерность сетки
// ============================================================
void test_mesh_uniform() {
    test_start("Сетка: равномерность (одинаковый шаг dx)");

    Mesh1D mesh;
    memset(&mesh, 0, sizeof(mesh));
    mesh_init(&mesh, 100, 0.0, 1.0);

    double dx = 1.0 / 100.0;
    int ok = 1;
    for (int i = 0; i < mesh.n_nodes; i++) {
        double expected = i * dx;
        if (fabs(mesh.x[i] - expected) > TOL) { ok = 0; break; }
    }
    // Границы точны
    if (fabs(mesh.x[0] - 0.0) > TOL || fabs(mesh.x[mesh.n_nodes-1] - 1.0) > TOL)
        ok = 0;
    // Разности между соседними узлами равны dx
    for (int i = 0; i < mesh.n_cells && ok; i++) {
        if (fabs((mesh.x[i+1] - mesh.x[i]) - dx) > TOL) ok = 0;
    }

    snprintf(tests[test_count].message, sizeof(tests[test_count].message),
             "dx = %.8f, x[0] = %.4f, x[%d] = %.4f, max err = %.3e",
             dx, mesh.x[0], mesh.n_nodes - 1, mesh.x[mesh.n_nodes - 1],
             fabs(mesh.x[50] - 0.5));
    if (!ok) tests[test_count].passed = 0;

    mesh_free(&mesh);
    test_end();
}

// ============================================================
// ТЕСТ 3: объёмы ячеек
// ============================================================
void test_mesh_volumes() {
    test_start("Сетка: объёмы ячеек V = dx, сумма V = длина области");

    Mesh1D mesh;
    memset(&mesh, 0, sizeof(mesh));
    mesh_init_sod(&mesh, 100, 0.0, 1.0, 0.5);

    double dx = 0.01;
    int ok = 1;
    double sumV = 0.0;
    for (int i = 0; i < mesh.n_cells; i++) {
        if (fabs(mesh.V[i] - dx) > TOL) ok = 0;
        if (fabs(mesh.xc[i] - (i + 0.5) * dx) > TOL) ok = 0;
        sumV += mesh.V[i];
    }
    if (fabs(sumV - 1.0) > TOL_SUM) ok = 0;

    snprintf(tests[test_count].message, sizeof(tests[test_count].message),
             "V[i] = %.6f для всех i, сумма V = %.10f (ожид. 1.0)",
             mesh.V[0], sumV);
    if (!ok) tests[test_count].passed = 0;

    mesh_free(&mesh);
    test_end();
}

// ============================================================
// ТЕСТ 4: начальные параметры Сода слева/справа
// ============================================================
void test_sod_states() {
    test_start("Сода: параметры слева (rho=1,p=1,u=0) и справа (rho=0.125,p=0.1,u=0)");

    Mesh1D mesh;
    memset(&mesh, 0, sizeof(mesh));
    mesh_init_sod(&mesh, 100, 0.0, 1.0, 0.5);

    int ok = 1;
    int n_left = 0, n_right = 0;
    for (int i = 0; i < mesh.n_cells; i++) {
        if (mesh.xc[i] < 0.5) {
            // Левая половина
            if (fabs(mesh.rho[i] - 1.0)   > TOL) ok = 0;
            if (fabs(mesh.p[i]    - 1.0)   > TOL) ok = 0;
            if (fabs(mesh.e[i]    - 1.5)   > 1e-14) ok = 0; // e = p/((g-1)rho) = 1.5 (gamma=5/3)
            n_left++;
        } else {
            // Правая половина
            if (fabs(mesh.rho[i] - 0.125)  > TOL) ok = 0;
            if (fabs(mesh.p[i]   - 0.1)    > TOL) ok = 0;
            if (fabs(mesh.e[i]   - 1.2) > 1e-14) ok = 0; // 0.1/((2/3)*0.125) = 1.2 (gamma=5/3)
            n_right++;
        }
    }
    // Все узловые скорости нулевые
    for (int i = 0; i < mesh.n_nodes; i++) {
        if (fabs(mesh.u[i]) > TOL) ok = 0;
    }
    if (n_left != 50 || n_right != 50) ok = 0;

    snprintf(tests[test_count].message, sizeof(tests[test_count].message),
             "слева: %d ячеек (rho=%.3f,p=%.3f,e=%.3f), справа: %d ячеек (rho=%.3f,p=%.3f)",
             n_left, mesh.rho[0], mesh.p[0], mesh.e[0],
             n_right, mesh.rho[99], mesh.p[99]);
    if (!ok) tests[test_count].passed = 0;

    mesh_free(&mesh);
    test_end();
}

// ============================================================
// ТЕСТ 5: положение разрыва при x = 0.5
// ============================================================
void test_sod_discontinuity_position() {
    test_start("Сода: разрыв расположен при x = 0.5");

    Mesh1D mesh;
    memset(&mesh, 0, sizeof(mesh));
    mesh_init_sod(&mesh, 100, 0.0, 1.0, 0.5);

    // Ячейка с индексом 49 — последняя левая (центр 0.495),
    // ячейка 50 — первая правая (центр 0.505).
    int ok = 1;
    if (fabs(mesh.x[50] - 0.5) > TOL) ok = 0;          // узел ровно на разрыве
    if (fabs(mesh.rho[49] - 1.0)   > TOL) ok = 0;      // левое состояние
    if (fabs(mesh.rho[50] - 0.125) > TOL) ok = 0;      // правое состояние
    if (fabs(mesh.p[49]   - 1.0)   > TOL) ok = 0;
    if (fabs(mesh.p[50]   - 0.1)   > TOL) ok = 0;

    // Нечётное число ячеек: разрыв внутри ячейки -> ячейка считается левой
    Mesh1D mesh_odd;
    memset(&mesh_odd, 0, sizeof(mesh_odd));
    mesh_init_sod(&mesh_odd, 101, 0.0, 1.0, 0.5);
    int idx = -1;
    for (int i = 0; i < mesh_odd.n_cells; i++) {
        if (mesh_odd.x[i] < 0.5 && 0.5 < mesh_odd.x[i+1]) idx = i;
    }
    if (idx < 0) ok = 0;
    else {
        if (fabs(mesh_odd.rho[idx] - 1.0) > TOL) ok = 0;
        if (idx + 1 < mesh_odd.n_cells &&
            fabs(mesh_odd.rho[idx+1] - 0.125) > TOL) ok = 0;
    }

    snprintf(tests[test_count].message, sizeof(tests[test_count].message),
             "x[50] = %.10f, rho[49]=%.3f, rho[50]=%.3f; нечётная сетка: разрыв в ячейке %d (левой)",
             mesh.x[50], mesh.rho[49], mesh.rho[50], idx);
    if (!ok) tests[test_count].passed = 0;

    mesh_free(&mesh);
    mesh_free(&mesh_odd);
    test_end();
}

// ============================================================
// ТЕСТ 6: сохранение массы (m = rho * V, полная масса постоянна)
// ============================================================
void test_sod_mass_conservation() {
    test_start("Сетка: массы m=rho*V, сохранение полной массы");

    Mesh1D mesh;
    memset(&mesh, 0, sizeof(mesh));
    mesh_init_sod(&mesh, 100, 0.0, 1.0, 0.5);

    int ok = 1;
    double total_mass = 0.0;
    // Накопление ошибок округления при суммировании ~ N*eps,
    // поэтому для интегральных величин используем TOL_SUM.
    double max_m_err = 0.0;
    for (int i = 0; i < mesh.n_cells; i++) {
        double err = fabs(mesh.m[i] - mesh.rho[i] * mesh.V[i]);
        if (err > max_m_err) max_m_err = err;
        total_mass += mesh.m[i];
    }
    if (max_m_err > TOL) ok = 0;
    // Аналитически: 0.5*1 + 0.5*0.125 = 0.5625
    const double expected = 0.5 * 1.0 + 0.5 * 0.125;
    // Суммирование 100 ячеек даёт накопленную ошибку ~ N*eps,
    // поэтому сравнение интегральной величины — с допуском TOL_SUM.
    if (fabs(total_mass - expected) > TOL_SUM) ok = 0;

    // Массы не меняются при возмущении координат узлов (LAGRANGE-шаг):
    // пересчитываем производные и убеждаемся, что m осталось прежним
    double m_before = mesh.m[10];
    mesh.x[11] += 1e-4;
    mesh_update_derived(&mesh);
    if (fabs(mesh.m[10] - m_before) > TOL) ok = 0;

    snprintf(tests[test_count].message, sizeof(tests[test_count].message),
             "суммарная масса = %.10f (ожид. %.10f), |dm|=%.2e, m[10] уцелела при изменении V",
             total_mass, expected, fabs(total_mass - expected));
    if (!ok) tests[test_count].passed = 0;

    mesh_free(&mesh);
    test_end();
}

// ============================================================
// ЗАПУСК ВСЕХ ТЕСТОВ MESH_1D
// ============================================================
void run_mesh_1d_tests() {
    test_mesh_node_counts();
    test_mesh_uniform();
    test_mesh_volumes();
    test_sod_states();
    test_sod_discontinuity_position();
    test_sod_mass_conservation();
}

void print_mesh_1d_test_results(FILE* f) {
    print_test_results(f, "РЕЗУЛЬТАТЫ ТЕСТОВ МОДУЛЯ 1: СЕТКА (mesh_1d)");
}
