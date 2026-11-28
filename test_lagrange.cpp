//
// Created by user on 27.11.2026.
//
#include "lagrange.h"
#include "test_framework.h"
// В начало файла, после #include
int vec3_approx_equal(Vec3 a, Vec3 b, double eps) {
    return fabs(a.x - b.x) < eps && fabs(a.y - b.y) < eps && fabs(a.z - b.z) < eps;
}

// ============================================================
// ТЕСТЫ ПЕРЕСЕЧЕНИЯ
// ============================================================
void test_symmetric_split() {
    test_start("Симметричное разделение куба по центру");

    Hexahedron hex;
    hex_init(&hex);
    double h = 1.0;
    hex.coords[0] = (Vec3){0,0,0}; hex.coords[1] = (Vec3){h,0,0};
    hex.coords[2] = (Vec3){h,h,0}; hex.coords[3] = (Vec3){0,h,0};
    hex.coords[4] = (Vec3){0,0,h}; hex.coords[5] = (Vec3){h,0,h};
    hex.coords[6] = (Vec3){h,h,h}; hex.coords[7] = (Vec3){0,h,h};

    Vec3 normal = {1, 0, 0};
    double distance = 0.0;

    IntersectionResult inter = intersect_hex_plane(&hex, normal, distance);

    if (inter.count == 4) {
        test_pass("4 точки пересечения");
    } else {
        char msg[100];
        sprintf(msg, "Ожидалось 4 точки, получено %d", inter.count);
        test_fail(msg);
    }
    test_end();
}

void test_asymmetric_split() {
    test_start("Асимметричное разделение (смещение на 0.3)");

    Hexahedron hex;
    hex_init(&hex);
    double h = 1.0;
    hex.coords[0] = (Vec3){0,0,0}; hex.coords[1] = (Vec3){h,0,0};
    hex.coords[2] = (Vec3){h,h,0}; hex.coords[3] = (Vec3){0,h,0};
    hex.coords[4] = (Vec3){0,0,h}; hex.coords[5] = (Vec3){h,0,h};
    hex.coords[6] = (Vec3){h,h,h}; hex.coords[7] = (Vec3){0,h,h};

    Vec3 normal = {1, 0, 0};
    double distance = 0.3;

    IntersectionResult inter = intersect_hex_plane(&hex, normal, distance);

    if (inter.count == 4) {
        test_pass("4 точки пересечения");
    } else {
        char msg[100];
        sprintf(msg, "Ожидалось 4 точки, получено %d", inter.count);
        test_fail(msg);
    }
    test_end();
}

void test_diagonal_split() {
    test_start("Диагональное разделение (нормаль X+Y)");

    Hexahedron hex;
    hex_init(&hex);
    double h = 1.0;
    hex.coords[0] = (Vec3){0,0,0}; hex.coords[1] = (Vec3){h,0,0};
    hex.coords[2] = (Vec3){h,h,0}; hex.coords[3] = (Vec3){0,h,0};
    hex.coords[4] = (Vec3){0,0,h}; hex.coords[5] = (Vec3){h,0,h};
    hex.coords[6] = (Vec3){h,h,h}; hex.coords[7] = (Vec3){0,h,h};

    Vec3 normal = vec3_normalize((Vec3){1, 1, 0});
    double distance = 0.0;

    IntersectionResult inter = intersect_hex_plane(&hex, normal, distance);

    if (inter.count == 4) {
        test_pass("4 точки пересечения (прямоугольник)");
    } else {
        char msg[100];
        sprintf(msg, "Ожидалось 4 точки, получено %d", inter.count);
        test_fail(msg);
    }
    test_end();
}

void test_no_intersection() {
    test_start("Нет пересечения (плоскость далеко)");

    Hexahedron hex;
    hex_init(&hex);
    double h = 1.0;
    hex.coords[0] = (Vec3){0,0,0}; hex.coords[1] = (Vec3){h,0,0};
    hex.coords[2] = (Vec3){h,h,0}; hex.coords[3] = (Vec3){0,h,0};
    hex.coords[4] = (Vec3){0,0,h}; hex.coords[5] = (Vec3){h,0,h};
    hex.coords[6] = (Vec3){h,h,h}; hex.coords[7] = (Vec3){0,h,h};

    Vec3 normal = {1, 0, 0};
    double distance = 1.5;

    IntersectionResult inter = intersect_hex_plane(&hex, normal, distance);

    if (inter.count == 0) {
        test_pass("0 точек пересечения");
    } else {
        char msg[100];
        sprintf(msg, "Ожидалось 0 точек, получено %d", inter.count);
        test_fail(msg);
    }
    test_end();
}

void test_corner_cut() {
    test_start("Отсечение угла (нормаль X+Y+Z)");

    Hexahedron hex;
    hex_init(&hex);
    double h = 1.0;
    hex.coords[0] = (Vec3){0,0,0}; hex.coords[1] = (Vec3){h,0,0};
    hex.coords[2] = (Vec3){h,h,0}; hex.coords[3] = (Vec3){0,h,0};
    hex.coords[4] = (Vec3){0,0,h}; hex.coords[5] = (Vec3){h,0,h};
    hex.coords[6] = (Vec3){h,h,h}; hex.coords[7] = (Vec3){0,h,h};

    Vec3 normal = vec3_normalize((Vec3){1, 1, 1});
    double distance = 0.4;

    IntersectionResult inter = intersect_hex_plane(&hex, normal, distance);

    if (inter.count >= 3) {
        char msg[100];
        sprintf(msg, "%d точек пересечения (треугольник или больше)", inter.count);
        test_pass(msg);
    } else {
        char msg[100];
        sprintf(msg, "Ожидалось >= 3 точек, получено %d", inter.count);
        test_fail(msg);
    }
    test_end();
}

// ============================================================
// ТЕСТЫ ЦЕНТРОИДОВ
// ============================================================
void test_centroids_symmetric() {
    test_start("Точные центроиды при симметричном разделении");

    Hexahedron hex;
    hex_init(&hex);
    double h = 1.0;
    hex.coords[0] = (Vec3){0,0,0}; hex.coords[1] = (Vec3){h,0,0};
    hex.coords[2] = (Vec3){h,h,0}; hex.coords[3] = (Vec3){0,h,0};
    hex.coords[4] = (Vec3){0,0,h}; hex.coords[5] = (Vec3){h,0,h};
    hex.coords[6] = (Vec3){h,h,h}; hex.coords[7] = (Vec3){0,h,h};

    Vec3 normal = {1, 0, 0};
    double distance = 0.0;

    IntersectionResult inter = intersect_hex_plane(&hex, normal, distance);
    SplitResult split = split_hexahedron(&hex, normal, distance, &inter);

    double err_x = fabs(split.centroid_A.x - 0.25);
    if (err_x < 0.01) {
        test_pass("Центроид A корректен");
    } else {
        char msg[100];
        sprintf(msg, "Центроид A.x = %.4f, ожидалось 0.25", split.centroid_A.x);
        test_fail(msg);
    }
    test_end();
}

// ============================================================
// ТЕСТЫ СКОРОСТЕЙ МАТЕРИАЛОВ
// ============================================================
void test_material_velocities_stretch() {
    test_start("Скорости материалов при чистом растяжении по X");

    Vec3 u_cell = {0, 0, 0};
    double D[3][3] = {{1.0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
    Vec3 center_cell = {0.5, 0.5, 0.5};
    Vec3 center_A = {0.25, 0.5, 0.5};
    Vec3 center_B = {0.75, 0.5, 0.5};

    Vec3 u_A, u_B;
    compute_material_velocities(u_cell, D, center_cell, center_A, center_B, &u_A, &u_B);

    double err = fabs(u_A.x - (-0.25));
    if (err < 1e-10) {
        test_pass("u_A.x корректна");
    } else {
        char msg[100];
        sprintf(msg, "u_A.x = %.6f, ожидалось -0.25", u_A.x);
        test_fail(msg);
    }
    test_end();
}

void test_material_velocities_shear() {
    test_start("Скорости материалов при чистом сдвиге");

    Vec3 u_cell = {0, 0, 0};
    double D[3][3] = {{0, 0.5, 0}, {0.5, 0, 0}, {0, 0, 0}};
    Vec3 center_cell = {0.5, 0.5, 0.5};
    Vec3 center_A = {0.5, 0.25, 0.5};
    Vec3 center_B = {0.5, 0.75, 0.5};

    Vec3 u_A, u_B;
    compute_material_velocities(u_cell, D, center_cell, center_A, center_B, &u_A, &u_B);

    double err = fabs(u_A.x - (-0.125));
    if (err < 1e-10) {
        test_pass("u_A.x корректна");
    } else {
        char msg[100];
        sprintf(msg, "u_A.x = %.6f, ожидалось -0.125", u_A.x);
        test_fail(msg);
    }
    test_end();
}
void test_interface_area_symmetric() {
    test_start("Площадь сечения при симметричном разделении");

    Hexahedron hex;
    hex_init(&hex);
    double h = 1.0;
    hex.coords[0] = (Vec3){0,0,0}; hex.coords[1] = (Vec3){h,0,0};
    hex.coords[2] = (Vec3){h,h,0}; hex.coords[3] = (Vec3){0,h,0};
    hex.coords[4] = (Vec3){0,0,h}; hex.coords[5] = (Vec3){h,0,h};
    hex.coords[6] = (Vec3){h,h,h}; hex.coords[7] = (Vec3){0,h,h};

    Vec3 normal = {1, 0, 0};
    double distance = 0.0;

    IntersectionResult inter = intersect_hex_plane(&hex, normal, distance);
    double area = compute_interface_area(inter.points, inter.count, normal);

    if (fabs(area - 1.0) < 0.01) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Площадь = %.6f (ожидалось 1.0)", area);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Площадь = %.6f, ожидалось 1.0", area);
        tests[test_count].passed = 0;
    }
    test_end();
}
// ============================================================
// ТЕСТЫ С ПРОВЕРКОЙ КООРДИНАТ ТОЧЕК ПЕРЕСЕЧЕНИЯ
// ============================================================
void test_intersection_points_symmetric() {
    test_start("Координаты точек пересечения при симметричном разделении");

    Hexahedron hex;
    hex_init(&hex);
    double h = 1.0;
    hex.coords[0] = (Vec3){0,0,0}; hex.coords[1] = (Vec3){h,0,0};
    hex.coords[2] = (Vec3){h,h,0}; hex.coords[3] = (Vec3){0,h,0};
    hex.coords[4] = (Vec3){0,0,h}; hex.coords[5] = (Vec3){h,0,h};
    hex.coords[6] = (Vec3){h,h,h}; hex.coords[7] = (Vec3){0,h,h};

    Vec3 normal = {1, 0, 0};
    double distance = 0.0;

    IntersectionResult inter = intersect_hex_plane(&hex, normal, distance);

    // Ожидаемые точки: (0.5, 0, 0), (0.5, 1, 0), (0.5, 1, 1), (0.5, 0, 1)
    Vec3 expected[4] = {
            {0.5, 0.0, 0.0},
            {0.5, 1.0, 0.0},
            {0.5, 1.0, 1.0},
            {0.5, 0.0, 1.0}
    };

    int all_correct = 1;
    if (inter.count != 4) {
        all_correct = 0;
    } else {
        // Проверяем, что каждая ожидаемая точка есть в результате
        for (int i = 0; i < 4; i++) {
            int found = 0;
            for (int j = 0; j < inter.count; j++) {
                if (vec3_approx_equal(inter.points[j], expected[i], 1e-6)) {
                    found = 1;
                    break;
                }
            }
            if (!found) {
                all_correct = 0;
                break;
            }
        }
    }

    if (all_correct) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Все 4 точки пересечения корректны");
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Точки пересечения не совпадают с ожидаемыми");
        tests[test_count].passed = 0;
    }
    test_end();
}

void test_intersection_points_diagonal() {
    test_start("Координаты точек пересечения при диагональном разделении");

    Hexahedron hex;
    hex_init(&hex);
    double h = 1.0;
    hex.coords[0] = (Vec3){0,0,0}; hex.coords[1] = (Vec3){h,0,0};
    hex.coords[2] = (Vec3){h,h,0}; hex.coords[3] = (Vec3){0,h,0};
    hex.coords[4] = (Vec3){0,0,h}; hex.coords[5] = (Vec3){h,0,h};
    hex.coords[6] = (Vec3){h,h,h}; hex.coords[7] = (Vec3){0,h,h};

    Vec3 normal = vec3_normalize((Vec3){1, 1, 0});
    double distance = 0.0;

    IntersectionResult inter = intersect_hex_plane(&hex, normal, distance);

    // Ожидаемые точки: (1, 0, 0), (1, 0, 1), (0, 1, 0), (0, 1, 1)
    Vec3 expected[4] = {
            {1.0, 0.0, 0.0},
            {1.0, 0.0, 1.0},
            {0.0, 1.0, 0.0},
            {0.0, 1.0, 1.0}
    };

    int all_correct = 1;
    if (inter.count != 4) {
        all_correct = 0;
    } else {
        for (int i = 0; i < 4; i++) {
            int found = 0;
            for (int j = 0; j < inter.count; j++) {
                if (vec3_approx_equal(inter.points[j], expected[i], 1e-6)) {
                    found = 1;
                    break;
                }
            }
            if (!found) {
                all_correct = 0;
                break;
            }
        }
    }

    if (all_correct) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Все 4 точки пересечения корректны");
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Точки пересечения не совпадают с ожидаемыми");
        tests[test_count].passed = 0;
    }
    test_end();
}

// ============================================================
// ТЕСТЫ С ПРОВЕРКОЙ КООРДИНАТ ЦЕНТРОИДОВ
// ============================================================
void test_centroids_coordinates_symmetric() {
    test_start("Координаты центроидов при симметричном разделении");

    Hexahedron hex;
    hex_init(&hex);
    double h = 1.0;
    hex.coords[0] = (Vec3){0,0,0}; hex.coords[1] = (Vec3){h,0,0};
    hex.coords[2] = (Vec3){h,h,0}; hex.coords[3] = (Vec3){0,h,0};
    hex.coords[4] = (Vec3){0,0,h}; hex.coords[5] = (Vec3){h,0,h};
    hex.coords[6] = (Vec3){h,h,h}; hex.coords[7] = (Vec3){0,h,h};

    Vec3 normal = {1, 0, 0};
    double distance = 0.0;

    IntersectionResult inter = intersect_hex_plane(&hex, normal, distance);
    SplitResult split = split_hexahedron(&hex, normal, distance, &inter);

    Vec3 expected_A = {0.25, 0.5, 0.5};
    Vec3 expected_B = {0.75, 0.5, 0.5};

    int correct = 1;
    if (!vec3_approx_equal(split.centroid_A, expected_A, 0.01)) {
        correct = 0;
    }
    if (!vec3_approx_equal(split.centroid_B, expected_B, 0.01)) {
        correct = 0;
    }

    if (correct) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Центроид A = (%.4f, %.4f, %.4f), B = (%.4f, %.4f, %.4f)",
                 split.centroid_A.x, split.centroid_A.y, split.centroid_A.z,
                 split.centroid_B.x, split.centroid_B.y, split.centroid_B.z);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Центроиды не совпадают с ожидаемыми");
        tests[test_count].passed = 0;
    }
    test_end();
}


void test_centroids_coordinates_diagonal() {
    test_start("Координаты центроидов при диагональном разделении");

    Hexahedron hex;
    hex_init(&hex);
    double h = 1.0;
    hex.coords[0] = (Vec3){0,0,0}; hex.coords[1] = (Vec3){h,0,0};
    hex.coords[2] = (Vec3){h,h,0}; hex.coords[3] = (Vec3){0,h,0};
    hex.coords[4] = (Vec3){0,0,h}; hex.coords[5] = (Vec3){h,0,h};
    hex.coords[6] = (Vec3){h,h,h}; hex.coords[7] = (Vec3){0,h,h};

    Vec3 normal = vec3_normalize((Vec3){1, 1, 0});
    double distance = 0.0;

    IntersectionResult inter = intersect_hex_plane(&hex, normal, distance);
    SplitResult split = split_hexahedron(&hex, normal, distance, &inter);

    // Ожидаемые значения (аналитически):
    // Материал A: вершины (0,0,0), (0,0,1) + 4 точки на плоскости
    // Центроид A = (1/3, 1/3, 1/2)
    // Материал B: вершины (1,1,0), (1,1,1) + 4 точки на плоскости
    // Центроид B = (2/3, 2/3, 1/2)

    Vec3 expected_A = {1.0/3.0, 1.0/3.0, 0.5};
    Vec3 expected_B = {2.0/3.0, 2.0/3.0, 0.5};

    int correct = 1;
    if (!vec3_approx_equal(split.centroid_A, expected_A, 0.01)) {
        correct = 0;
    }
    if (!vec3_approx_equal(split.centroid_B, expected_B, 0.01)) {
        correct = 0;
    }

    if (correct) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Центроид A = (%.4f, %.4f, %.4f) ≈ (1/3, 1/3, 1/2)\n"
                 "  Центроид B = (%.4f, %.4f, %.4f) ≈ (2/3, 2/3, 1/2)",
                 split.centroid_A.x, split.centroid_A.y, split.centroid_A.z,
                 split.centroid_B.x, split.centroid_B.y, split.centroid_B.z);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Центроиды не совпадают с ожидаемыми:\n"
                 "  A = (%.4f, %.4f, %.4f), ожидалось (%.4f, %.4f, %.4f)\n"
                 "  B = (%.4f, %.4f, %.4f), ожидалось (%.4f, %.4f, %.4f)",
                 split.centroid_A.x, split.centroid_A.y, split.centroid_A.z,
                 expected_A.x, expected_A.y, expected_A.z,
                 split.centroid_B.x, split.centroid_B.y, split.centroid_B.z,
                 expected_B.x, expected_B.y, expected_B.z);
        tests[test_count].passed = 0;
    }
    test_end();
}
// ============================================================
// ТЕСТ С ПРОВЕРКОЙ КОЛИЧЕСТВА ВЕРШИН
// ============================================================
void test_vertex_counts_symmetric() {
    test_start("Количество вершин в каждом материале при симметричном разделении");

    Hexahedron hex;
    hex_init(&hex);
    double h = 1.0;
    hex.coords[0] = (Vec3){0,0,0}; hex.coords[1] = (Vec3){h,0,0};
    hex.coords[2] = (Vec3){h,h,0}; hex.coords[3] = (Vec3){0,h,0};
    hex.coords[4] = (Vec3){0,0,h}; hex.coords[5] = (Vec3){h,0,h};
    hex.coords[6] = (Vec3){h,h,h}; hex.coords[7] = (Vec3){0,h,h};

    Vec3 normal = {1, 0, 0};
    double distance = 0.0;

    IntersectionResult inter = intersect_hex_plane(&hex, normal, distance);
    SplitResult split = split_hexahedron(&hex, normal, distance, &inter);

    // При симметричном разделении: 4 вершины куба + 4 точки пересечения = 8 вершин в каждом материале
    int correct = 1;
    if (split.verts_A_count != 8 || split.verts_B_count != 8) {
        correct = 0;
    }

    if (correct) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Вершин A: %d, B: %d (ожидалось 8 и 8)",
                 split.verts_A_count, split.verts_B_count);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Неверное количество вершин: A=%d, B=%d (ожидалось 8 и 8)",
                 split.verts_A_count, split.verts_B_count);
        tests[test_count].passed = 0;
    }
    test_end();
}
void test_interface_area_diagonal() {
    test_start("Площадь сечения при диагональном разделении");

    Hexahedron hex;
    hex_init(&hex);
    double h = 1.0;
    hex.coords[0] = (Vec3){0,0,0}; hex.coords[1] = (Vec3){h,0,0};
    hex.coords[2] = (Vec3){h,h,0}; hex.coords[3] = (Vec3){0,h,0};
    hex.coords[4] = (Vec3){0,0,h}; hex.coords[5] = (Vec3){h,0,h};
    hex.coords[6] = (Vec3){h,h,h}; hex.coords[7] = (Vec3){0,h,h};

    Vec3 normal = vec3_normalize((Vec3){1, 1, 0});
    double distance = 0.0;

    IntersectionResult inter = intersect_hex_plane(&hex, normal, distance);
    double area = compute_interface_area(inter.points, inter.count, normal);
    double expected = sqrt(2.0);

    if (fabs(area - expected) < 0.01) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Площадь = %.6f (ожидалось %.6f)", area, expected);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Площадь = %.6f, ожидалось %.6f, точек %d", area, expected, inter.count);
        tests[test_count].passed = 0;
    }
    test_end();
}

// ============================================================
// ТЕСТЫ НА ВЫРОЖДЕННЫЕ СЛУЧАИ
// ============================================================

void test_plane_through_edge() {
    test_start("Плоскость через ребро куба");

    Hexahedron hex;
    hex_init(&hex);
    double h = 1.0;
    hex.coords[0] = (Vec3){0,0,0}; hex.coords[1] = (Vec3){h,0,0};
    hex.coords[2] = (Vec3){h,h,0}; hex.coords[3] = (Vec3){0,h,0};
    hex.coords[4] = (Vec3){0,0,h}; hex.coords[5] = (Vec3){h,0,h};
    hex.coords[6] = (Vec3){h,h,h}; hex.coords[7] = (Vec3){0,h,h};

    // Плоскость y=0 проходит через ребро от (0,0,0) до (1,0,0)
    Vec3 normal = {0, 1, 0};
    double distance = -0.5;  // plane_offset = 0.5 + (-0.5) = 0

    IntersectionResult inter = intersect_hex_plane(&hex, normal, distance);

    // Ожидаемо: плоскость содержит 2 вершины (0,0,0) и (1,0,0)
    // и пересекает 2 противоположных ребра: (0,0,1)-(0,1,1) и (1,0,1)-(1,1,1)
    // Итого: 4 точки пересечения

    if (inter.count == 4) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "4 точки пересечения (ребро в плоскости)");
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Ожидалось 4 точки, получено %d", inter.count);
        tests[test_count].passed = 0;
    }
    test_end();
}

void test_plane_tangent_at_vertex() {
    test_start("Плоскость касается только одной вершины");

    Hexahedron hex;
    hex_init(&hex);
    double h = 1.0;
    hex.coords[0] = (Vec3){0,0,0}; hex.coords[1] = (Vec3){h,0,0};
    hex.coords[2] = (Vec3){h,h,0}; hex.coords[3] = (Vec3){0,h,0};
    hex.coords[4] = (Vec3){0,0,h}; hex.coords[5] = (Vec3){h,0,h};
    hex.coords[6] = (Vec3){h,h,h}; hex.coords[7] = (Vec3){0,h,h};

    // Плоскость x+y+z=0 проходит только через вершину (0,0,0)
    Vec3 normal = vec3_normalize((Vec3){1, 1, 1});
    double distance = -normal.x * 0.5 - normal.y * 0.5 - normal.z * 0.5;  // чтобы plane_offset = 0

    IntersectionResult inter = intersect_hex_plane(&hex, normal, distance);

    // Ожидаемо: 0 точек пересечения (плоскость касается только вершины, но не пересекает рёбра)
    // Или 1 точка, если вершина считается

    if (inter.count <= 1) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "%d точек пересечения (касание в вершине)", inter.count);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Ожидалось <= 1 точки, получено %d", inter.count);
        tests[test_count].passed = 0;
    }
    test_end();
}

void test_small_volume_fraction() {
    test_start("Малый относительный объём одной компоненты (1e-5)");

    Hexahedron hex;
    hex_init(&hex);
    double h = 1.0;
    hex.coords[0] = (Vec3){0,0,0}; hex.coords[1] = (Vec3){h,0,0};
    hex.coords[2] = (Vec3){h,h,0}; hex.coords[3] = (Vec3){0,h,0};
    hex.coords[4] = (Vec3){0,0,h}; hex.coords[5] = (Vec3){h,0,h};
    hex.coords[6] = (Vec3){h,h,h}; hex.coords[7] = (Vec3){0,h,h};

    // Плоскость x = 0.99999 (очень близко к грани x=1)
    Vec3 normal = {1, 0, 0};
    double distance = 0.99999 - 0.5;  // = 0.49999

    IntersectionResult inter = intersect_hex_plane(&hex, normal, distance);
    SplitResult split = split_hexahedron(&hex, normal, distance, &inter);

    // Ожидаемо: 4 точки пересечения
    // Материал B (справа от плоскости) должен иметь малый объём
    // Центроид B должен быть близок к x=1

    int correct = 1;
    if (inter.count != 4) {
        correct = 0;
    }
    if (fabs(split.centroid_B.x - 1.0) > 0.001) {
        correct = 0;
    }
    if (split.verts_B_count < 4) {
        correct = 0;
    }

    if (correct) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "4 точки пересечения, центроид B.x = %.6f (близко к 1.0), вершин B: %d",
                 split.centroid_B.x, split.verts_B_count);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Проблема с малым объёмом: точек=%d, центроид B.x=%.6f, вершин B=%d",
                 inter.count, split.centroid_B.x, split.verts_B_count);
        tests[test_count].passed = 0;
    }
    test_end();
}

void test_very_small_volume_fraction() {
    test_start("Очень малый относительный объём (1e-10)");

    Hexahedron hex;
    hex_init(&hex);
    double h = 1.0;
    hex.coords[0] = (Vec3){0,0,0}; hex.coords[1] = (Vec3){h,0,0};
    hex.coords[2] = (Vec3){h,h,0}; hex.coords[3] = (Vec3){0,h,0};
    hex.coords[4] = (Vec3){0,0,h}; hex.coords[5] = (Vec3){h,0,h};
    hex.coords[6] = (Vec3){h,h,h}; hex.coords[7] = (Vec3){0,h,h};

    // Плоскость x = 1 - 1e-10
    Vec3 normal = {1, 0, 0};
    double distance = (1.0 - 1e-10) - 0.5;

    IntersectionResult inter = intersect_hex_plane(&hex, normal, distance);
    SplitResult split = split_hexahedron(&hex, normal, distance, &inter);

    // Даже при очень малом объёме код должен работать без краха
    int correct = 1;
    if (inter.count != 4) {
        correct = 0;
    }
    if (split.verts_B_count < 4) {
        correct = 0;
    }

    if (correct) {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Код устойчив при объёме ~1e-10: точек=%d, вершин B=%d",
                 inter.count, split.verts_B_count);
    } else {
        snprintf(tests[test_count].message, sizeof(tests[test_count].message),
                 "Код не устойчив при малом объёме: точек=%d, вершин B=%d",
                 inter.count, split.verts_B_count);
        tests[test_count].passed = 0;
    }
    test_end();
}
// ============================================================
// ЗАПУСК ВСЕХ ТЕСТОВ
// ============================================================
void run_all_tests() {
    test_symmetric_split();
    test_asymmetric_split();
    test_diagonal_split();
    test_no_intersection();
    test_corner_cut();
    test_centroids_symmetric();
    test_material_velocities_stretch();
    test_material_velocities_shear();
    test_interface_area_diagonal();
    test_interface_area_symmetric();
    test_intersection_points_symmetric();      // ← новое
    test_intersection_points_diagonal();       // ← новое
    test_centroids_coordinates_symmetric();    // ← новое
    test_centroids_coordinates_diagonal();     // ← новое
    test_vertex_counts_symmetric();            // ← новое

    test_plane_through_edge();           // ← новое
    test_plane_tangent_at_vertex();      // ← новое
    test_small_volume_fraction();        // ← новое
    test_very_small_volume_fraction();   // ← новое
}

void print_test_results(FILE* f) {
    fprintf(f, "========================================\n");
    fprintf(f, "РЕЗУЛЬТАТЫ ТЕСТИРОВАНИЯ\n");
    fprintf(f, "========================================\n\n");

    int passed = 0, failed = 0;
    for (int i = 0; i < test_count; i++) {
        const char* status = tests[i].passed ? "PASS" : "FAIL";
        fprintf(f, "[%s] %s\n", status, tests[i].name);
        fprintf(f, "  %s\n\n", tests[i].message);
        if (tests[i].passed) passed++; else failed++;
    }

    fprintf(f, "========================================\n");
    fprintf(f, "ИТОГО: %d тестов, %d пройдено, %d провалено\n",
            test_count, passed, failed);
    fprintf(f, "========================================\n");
}