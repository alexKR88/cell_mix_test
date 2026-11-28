#ifndef LAGRANGE_H
#define LAGRANGE_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define NUM_NODES     8
#define NUM_FACES     6
#define NUM_EDGES    12
#define MAX_INTERSECTIONS 12
#define MAX_VERTICES 20

// ============================================================
// ВЕКТОР 3D
// ============================================================
typedef struct {
    double x, y, z;
} Vec3;

Vec3 vec3_add(Vec3 a, Vec3 b);
Vec3 vec3_sub(Vec3 a, Vec3 b);
Vec3 vec3_scale(Vec3 v, double s);
double vec3_dot(Vec3 a, Vec3 b);
Vec3 vec3_cross(Vec3 a, Vec3 b);
double vec3_norm(Vec3 v);
Vec3 vec3_normalize(Vec3 v);

// ============================================================
// ШЕСТИГРАННИК
// ============================================================
typedef struct {
    Vec3 coords[NUM_NODES];
    int edges[NUM_EDGES][2];
    int faces[NUM_FACES][4];
} Hexahedron;

void hex_init(Hexahedron* hex);
Vec3 hex_center(const Hexahedron* hex);
double hex_volume(const Hexahedron* hex);

// ============================================================
// ПЕРЕСЕЧЕНИЕ С ПЛОСКОСТЬЮ
// ============================================================
typedef struct {
    Vec3 points[MAX_INTERSECTIONS];
    int count;
} IntersectionResult;

IntersectionResult intersect_hex_plane(const Hexahedron* hex, Vec3 normal, double distance);

// ============================================================
// СОРТИРОВКА ТОЧЕК И ПЛОЩАДЬ
// ============================================================
void sort_intersection_points(Vec3* points, int count, Vec3 normal);
double compute_interface_area(const Vec3* points, int count, Vec3 normal);

// ============================================================
// РАЗДЕЛЕНИЕ ШЕСТИГРАННИКА
// ============================================================
typedef struct {
    Vec3 centroid_A;
    Vec3 centroid_B;
    int verts_A_count;
    int verts_B_count;
} SplitResult;

SplitResult split_hexahedron(const Hexahedron* hex, Vec3 normal, double distance,
                             const IntersectionResult* intersections);

// ============================================================
// ЦЕНТРОИД
// ============================================================
Vec3 compute_centroid(const Vec3* vertices, int count);

// ============================================================
// ТЕНЗОР СКОРОСТЕЙ ДЕФОРМАЦИЙ И СКОРОСТИ МАТЕРИАЛОВ
// ============================================================
void compute_strain_rate_tensor(const Hexahedron* hex, const Vec3 velocities[NUM_NODES],
                                double D[3][3]);

void compute_material_velocities(const Vec3 u_cell, const double D[3][3],
                                 Vec3 center_cell, Vec3 center_A, Vec3 center_B,
                                 Vec3* u_A, Vec3* u_B);
// Вычисление приближённого объёма отсечённой части
double compute_subvolume_approx(const Vec3* vertices, int count, Vec3 plane_point, Vec3 normal);
// Полный градиент скорости ∇u (НЕ симметризованный!)
// Используется для интерполяции скоростей в центроиды материалов
void compute_velocity_gradient(const Hexahedron* hex, const Vec3 velocities[NUM_NODES],
                               double grad[3][3]);
#endif // LAGRANGE_H