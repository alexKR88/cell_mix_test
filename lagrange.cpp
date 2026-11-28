//
// Created by user on 27.11.2026.
//
#include "lagrange.h"

// ============================================================
// ВЕКТОРНАЯ АРИФМЕТИКА
// ============================================================
Vec3 vec3_add(Vec3 a, Vec3 b) { return (Vec3){a.x+b.x, a.y+b.y, a.z+b.z}; }
Vec3 vec3_sub(Vec3 a, Vec3 b) { return (Vec3){a.x-b.x, a.y-b.y, a.z-b.z}; }
Vec3 vec3_scale(Vec3 v, double s) { return (Vec3){v.x*s, v.y*s, v.z*s}; }
double vec3_dot(Vec3 a, Vec3 b) { return a.x*b.x + a.y*b.y + a.z*b.z; }

Vec3 vec3_cross(Vec3 a, Vec3 b) {
    return (Vec3){
            a.y*b.z - a.z*b.y,
            a.z*b.x - a.x*b.z,
            a.x*b.y - a.y*b.x
    };
}

double vec3_norm(Vec3 v) {
    return sqrt(v.x*v.x + v.y*v.y + v.z*v.z);
}

Vec3 vec3_normalize(Vec3 v) {
    double n = vec3_norm(v);
    if (n < 1e-15) return (Vec3){0, 0, 0};
    return (Vec3){v.x/n, v.y/n, v.z/n};
}

// ============================================================
// ШЕСТИГРАННИК
// ============================================================
void hex_init(Hexahedron* hex) {
    // Рёбра
    int edges[NUM_EDGES][2] = {
            {0,1}, {1,2}, {2,3}, {3,0},
            {4,5}, {5,6}, {6,7}, {7,4},
            {0,4}, {1,5}, {2,6}, {3,7}
    };
    memcpy(hex->edges, edges, sizeof(edges));

    // Грани
    int faces[NUM_FACES][4] = {
            {0,1,2,3}, {4,7,6,5}, {0,4,5,1},
            {2,6,7,3}, {0,3,7,4}, {1,5,6,2}
    };
    memcpy(hex->faces, faces, sizeof(faces));
}

Vec3 hex_center(const Hexahedron* hex) {
    Vec3 c = {0, 0, 0};
    for (int i = 0; i < NUM_NODES; i++) {
        c = vec3_add(c, hex->coords[i]);
    }
    return vec3_scale(c, 1.0 / NUM_NODES);
}

double hex_volume(const Hexahedron* hex) {
    Vec3 c = hex_center(hex);
    double vol = 0.0;

    for (int f = 0; f < NUM_FACES; f++) {
        Vec3 v0 = vec3_sub(hex->coords[hex->faces[f][0]], c);
        Vec3 v1 = vec3_sub(hex->coords[hex->faces[f][1]], c);
        Vec3 v2 = vec3_sub(hex->coords[hex->faces[f][2]], c);
        Vec3 v3 = vec3_sub(hex->coords[hex->faces[f][3]], c);

        double det1 = v0.x*(v1.y*v2.z - v1.z*v2.y) -
                      v0.y*(v1.x*v2.z - v1.z*v2.x) +
                      v0.z*(v1.x*v2.y - v1.y*v2.x);
        double det2 = v0.x*(v2.y*v3.z - v2.z*v3.y) -
                      v0.y*(v2.x*v3.z - v2.z*v3.x) +
                      v0.z*(v2.x*v3.y - v2.y*v3.x);

        vol += fabs(det1) / 6.0 + fabs(det2) / 6.0;
    }
    return vol;
}

// ============================================================
// ПЕРЕСЕЧЕНИЕ С ПЛОСКОСТЬЮ
// ============================================================
IntersectionResult intersect_hex_plane(const Hexahedron* hex, Vec3 normal, double distance) {
    IntersectionResult result = {0};
    Vec3 center = hex_center(hex);
    double plane_offset = vec3_dot(normal, center) + distance;

    // Адаптивный порог: зависит от размера ячейки
    double char_size = 0.0;
    for (int i = 0; i < NUM_NODES; i++) {
        double d = vec3_norm(vec3_sub(hex->coords[i], center));
        if (d > char_size) char_size = d;
    }
    double eps = 1e-9 * (char_size > 1e-15 ? char_size : 1.0);

    // Предварительно вычисляем расстояния всех вершин до плоскости
    double dists[NUM_NODES];
    for (int i = 0; i < NUM_NODES; i++) {
        dists[i] = vec3_dot(normal, hex->coords[i]) - plane_offset;
    }

    // Функция добавления точки с проверкой дубликатов
#define ADD_POINT(p) do { \
        int is_dup = 0; \
        for (int _k = 0; _k < result.count; _k++) { \
            if (vec3_norm(vec3_sub(result.points[_k], (p))) < eps) { \
                is_dup = 1; break; \
            } \
        } \
        if (!is_dup && result.count < MAX_INTERSECTIONS) { \
            result.points[result.count++] = (p); \
        } \
    } while(0)

    for (int e = 0; e < NUM_EDGES; e++) {
        int i1 = hex->edges[e][0];
        int i2 = hex->edges[e][1];
        Vec3 p1 = hex->coords[i1];
        Vec3 p2 = hex->coords[i2];
        double d1 = dists[i1];
        double d2 = dists[i2];

        int s1 = (d1 > eps) ? 1 : ((d1 < -eps) ? -1 : 0);
        int s2 = (d2 > eps) ? 1 : ((d2 < -eps) ? -1 : 0);

        if (s1 == 0 && s2 == 0) {
            // Ребро лежит в плоскости — добавляем оба конца
            ADD_POINT(p1);
            ADD_POINT(p2);
        } else if (s1 == 0 && s2 != 0) {
            // p1 на плоскости, p2 нет — пересечение в p1
            ADD_POINT(p1);
        } else if (s2 == 0 && s1 != 0) {
            // p2 на плоскости, p1 нет — пересечение в p2
            ADD_POINT(p2);
        } else if (s1 * s2 < 0) {
            // Знаки разные — пересечение внутри ребра
            double t = fabs(d1) / (fabs(d1) + fabs(d2));
            Vec3 p_int = vec3_add(p1, vec3_scale(vec3_sub(p2, p1), t));
            ADD_POINT(p_int);
        }
    }

#undef ADD_POINT
    return result;
}

// ============================================================
// СОРТИРОВКА ТОЧЕК ПО УГЛУ (для вычисления площади)
// ============================================================
void sort_intersection_points(Vec3* points, int count, Vec3 normal) {
    if (count < 3) return;

    // Центроид точек
    Vec3 centroid = {0, 0, 0};
    for (int i = 0; i < count; i++) {
        centroid = vec3_add(centroid, points[i]);
    }
    centroid = vec3_scale(centroid, 1.0 / count);

    // Базис в плоскости сечения
    Vec3 e1 = vec3_normalize(vec3_sub(points[0], centroid));
    Vec3 e2 = vec3_normalize(vec3_cross(normal, e1));

    // Вычисляем углы для каждой точки
    double angles[MAX_INTERSECTIONS];
    for (int i = 0; i < count; i++) {
        Vec3 v = vec3_sub(points[i], centroid);
        double x = vec3_dot(v, e1);
        double y = vec3_dot(v, e2);
        angles[i] = atan2(y, x);
    }

    // Сортировка пузырьком (для малого числа точек это быстрее и надёжнее qsort)
    for (int i = 0; i < count - 1; i++) {
        for (int j = 0; j < count - i - 1; j++) {
            if (angles[j] > angles[j + 1]) {
                // Меняем углы
                double temp_angle = angles[j];
                angles[j] = angles[j + 1];
                angles[j + 1] = temp_angle;

                // Меняем точки
                Vec3 temp_point = points[j];
                points[j] = points[j + 1];
                points[j + 1] = temp_point;
            }
        }
    }
}

// ============================================================
// ПЛОЩАДЬ СЕЧЕНИЯ
// ============================================================
double compute_interface_area(const Vec3* points, int count, Vec3 normal) {
    if (count < 3) return 0.0;

    // Копируем точки для сортировки (не модифицируем исходный массив)
    Vec3 sorted[MAX_INTERSECTIONS];
    memcpy(sorted, points, count * sizeof(Vec3));
    sort_intersection_points(sorted, count, normal);

    // Центроид отсортированных точек
    Vec3 centroid = {0, 0, 0};
    for (int i = 0; i < count; i++) {
        centroid = vec3_add(centroid, sorted[i]);
    }
    centroid = vec3_scale(centroid, 1.0 / count);

    // Площадь через сумму треугольников от центроида
    double area = 0.0;
    for (int i = 0; i < count; i++) {
        Vec3 v1 = vec3_sub(sorted[i], centroid);
        Vec3 v2 = vec3_sub(sorted[(i + 1) % count], centroid);
        Vec3 cross = vec3_cross(v1, v2);
        area += 0.5 * fabs(vec3_dot(cross, normal));
    }
    return area;
}

// ============================================================
// ЦЕНТРОИДЫ
// ============================================================
Vec3 compute_centroid(const Vec3* vertices, int count) {
    if (count == 0) return (Vec3){0, 0, 0};
    Vec3 c = {0, 0, 0};
    for (int i = 0; i < count; i++) {
        c = vec3_add(c, vertices[i]);
    }
    return vec3_scale(c, 1.0 / count);
}




SplitResult split_hexahedron(const Hexahedron* hex, Vec3 normal, double distance,
                             const IntersectionResult* intersections) {
    SplitResult result = {0};
    Vec3 center = hex_center(hex);
    double plane_offset = vec3_dot(normal, center) + distance;

    // Адаптивный порог для проверки дубликатов
    double char_size = 0.0;
    for (int i = 0; i < NUM_NODES; i++) {
        double d = vec3_norm(vec3_sub(hex->coords[i], center));
        if (d > char_size) char_size = d;
    }
    double eps = 1e-9 * (char_size > 1e-15 ? char_size : 1.0);

    // Функция добавления вершины с проверкой дубликатов
#define ADD_VERTEX(arr, count, p) do { \
        int is_dup = 0; \
        for (int _k = 0; _k < (count); _k++) { \
            if (vec3_norm(vec3_sub((arr)[_k], (p))) < eps) { \
                is_dup = 1; break; \
            } \
        } \
        if (!is_dup && (count) < MAX_VERTICES) { \
            (arr)[(count)++] = (p); \
        } \
    } while(0)

    Vec3 verts_A[MAX_VERTICES], verts_B[MAX_VERTICES];
    int count_A = 0, count_B = 0;

    // Классификация вершин
    for (int i = 0; i < NUM_NODES; i++) {
        double dist = vec3_dot(normal, hex->coords[i]) - plane_offset;
        if (dist < -eps) {
            ADD_VERTEX(verts_A, count_A, hex->coords[i]);
        } else if (dist > eps) {
            ADD_VERTEX(verts_B, count_B, hex->coords[i]);
        } else {
            // Вершина на плоскости — добавляем в оба материала
            ADD_VERTEX(verts_A, count_A, hex->coords[i]);
            ADD_VERTEX(verts_B, count_B, hex->coords[i]);
        }
    }

    // Добавление точек пересечения (с проверкой дубликатов)
    for (int i = 0; i < intersections->count; i++) {
        ADD_VERTEX(verts_A, count_A, intersections->points[i]);
        ADD_VERTEX(verts_B, count_B, intersections->points[i]);
    }

#undef ADD_VERTEX

    result.centroid_A = compute_centroid(verts_A, count_A);
    result.centroid_B = compute_centroid(verts_B, count_B);
    result.verts_A_count = count_A;
    result.verts_B_count = count_B;

    return result;
}
// ============================================================
// ТЕНЗОР СКОРОСТЕЙ ДЕФОРМАЦИЙ
// ============================================================
void compute_strain_rate_tensor(const Hexahedron* hex, const Vec3 velocities[NUM_NODES],
                                double D[3][3]) {
    Vec3 center = hex_center(hex);
    double volume = hex_volume(hex);

    if (volume < 1e-15) {
        memset(D, 0, sizeof(double) * 9);
        return;
    }

    // Обнуляем
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            D[i][j] = 0.0;

    // Интеграл по граням: D_ij = 0.5 * (grad_ij + grad_ji)
    for (int f = 0; f < NUM_FACES; f++) {
        Vec3 u_face = {0, 0, 0};
        for (int i = 0; i < 4; i++) {
            u_face = vec3_add(u_face, velocities[hex->faces[f][i]]);
        }
        u_face = vec3_scale(u_face, 0.25);

        Vec3 d1 = vec3_sub(hex->coords[hex->faces[f][2]], hex->coords[hex->faces[f][0]]);
        Vec3 d2 = vec3_sub(hex->coords[hex->faces[f][3]], hex->coords[hex->faces[f][1]]);
        Vec3 S = vec3_scale(vec3_cross(d1, d2), 0.5);

        double u[3] = {u_face.x, u_face.y, u_face.z};
        double s[3] = {S.x, S.y, S.z};

        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
                D[i][j] += u[i] * s[j];
    }

    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            D[i][j] = 0.5 * (D[i][j] + D[j][i]) / volume;
}

void compute_material_velocities(const Vec3 u_cell, const double D[3][3],
                                 Vec3 center_cell, Vec3 center_A, Vec3 center_B,
                                 Vec3* u_A, Vec3* u_B) {
    Vec3 dx_A = vec3_sub(center_A, center_cell);
    Vec3 dx_B = vec3_sub(center_B, center_cell);

    double dx_A_arr[3] = {dx_A.x, dx_A.y, dx_A.z};
    double dx_B_arr[3] = {dx_B.x, dx_B.y, dx_B.z};

    *u_A = u_cell;
    *u_B = u_cell;

    double u_A_arr[3] = {u_cell.x, u_cell.y, u_cell.z};
    double u_B_arr[3] = {u_cell.x, u_cell.y, u_cell.z};

    for (int i = 0; i < 3; i++) {
        double du_A = 0.0, du_B = 0.0;
        for (int j = 0; j < 3; j++) {
            du_A += D[i][j] * dx_A_arr[j];
            du_B += D[i][j] * dx_B_arr[j];
        }
        u_A_arr[i] += du_A;
        u_B_arr[i] += du_B;
    }

    *u_A = (Vec3){u_A_arr[0], u_A_arr[1], u_A_arr[2]};
    *u_B = (Vec3){u_B_arr[0], u_B_arr[1], u_B_arr[2]};
}
double compute_subvolume_approx(const Vec3* vertices, int count, Vec3 plane_point, Vec3 normal) {
    if (count < 4) return 0.0;

    // Вычисляем центроид вершин
    Vec3 centroid = compute_centroid(vertices, count);

    // Вычисляем среднее расстояние от центроида до плоскости
    Vec3 d = vec3_sub(centroid, plane_point);
    double distance = vec3_dot(d, normal);

    // Приближённый объём = площадь_сечения * расстояние
    // Но у нас нет площади сечения, поэтому используем эвристику:
    // Объём ≈ (1/3) * площадь_основания * высота
    // где высота = distance, а площадь_основания оценивается через разброс вершин

    // Вычисляем характерный размер основания (среднее расстояние вершин от центроида в плоскости)
    double avg_radius = 0.0;
    for (int i = 0; i < count; i++) {
        Vec3 v = vec3_sub(vertices[i], centroid);
        // Проекция на плоскость
        double proj = vec3_dot(v, normal);
        Vec3 v_plane = vec3_sub(v, vec3_scale(normal, proj));
        avg_radius += vec3_norm(v_plane);
    }
    avg_radius /= count;

    // Приближённая площадь основания (круг)
    double base_area = M_PI * avg_radius * avg_radius;

    // Объём конуса/пирамиды
    double volume = (1.0 / 3.0) * base_area * fabs(distance);

    return volume;
}
void compute_velocity_gradient(const Hexahedron* hex, const Vec3 velocities[NUM_NODES],
                               double grad[3][3]) {
    double volume = hex_volume(hex);

    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            grad[i][j] = 0.0;

    if (volume < 1e-15) return;

    // grad_ij = (1/V) * ∮ u_i * S_j
    for (int f = 0; f < NUM_FACES; f++) {
        Vec3 u_face = {0, 0, 0};
        for (int i = 0; i < 4; i++) {
            u_face = vec3_add(u_face, velocities[hex->faces[f][i]]);
        }
        u_face = vec3_scale(u_face, 0.25);

        Vec3 d1 = vec3_sub(hex->coords[hex->faces[f][2]], hex->coords[hex->faces[f][0]]);
        Vec3 d2 = vec3_sub(hex->coords[hex->faces[f][3]], hex->coords[hex->faces[f][1]]);
        Vec3 S = vec3_scale(vec3_cross(d1, d2), 0.5);

        double u[3] = {u_face.x, u_face.y, u_face.z};
        double s[3] = {S.x, S.y, S.z};

        for (int i = 0; i < 3; i++)
            for (int j = 0; j < 3; j++)
                grad[i][j] += u[i] * s[j];
    }

    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            grad[i][j] /= volume;
    // ВНИМАНИЕ: здесь НЕТ симметризации 0.5*(grad+grad^T)!
}