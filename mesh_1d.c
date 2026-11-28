//
// mesh_1d.c — Модуль 1: Сетка и инициализация (1D ALE, задача Сода)
//
// Стиль C11, snake_case — см. README.md, раздел 7 (конвенции кода).
//

#include "mesh_1d.h"

// ============================================================
// ВСПОМОГАТЕЛЬНЫЕ: выделение занулённого блока под все массивы
// ============================================================
static double* alloc_zeroed(int n) {
    if (n <= 0) return NULL;
    double* ptr = (double*)calloc((size_t)n, sizeof(double));
    return ptr;
}

static void free_all_arrays(Mesh1D* mesh) {
    if (!mesh) return;
    // Порядок важен: сначала освобождаем, затем обнуляем структуру.
    // Вызывающий обязан передать либо обнулённую (memset/calloc),
    // либо корректно инициализированную сетку.
    free(mesh->x);
    free(mesh->u);
    free(mesh->xc);
    free(mesh->V);
    free(mesh->rho);
    free(mesh->p);
    free(mesh->e);
    free(mesh->m);
    memset(mesh, 0, sizeof(Mesh1D));
}

// ============================================================
// mesh_init — равномерная сетка
// ============================================================
int mesh_init(Mesh1D* mesh, int n_cells, double xmin, double xmax) {
    if (!mesh) return -1;
    if (n_cells < 1) return -1;
    if (xmax <= xmin) return -1;

    // На случай повторного вызова — освободить старую память
    free_all_arrays(mesh);

    int n_nodes = n_cells + 1;

    mesh->n_nodes = n_nodes;
    mesh->n_cells = n_cells;
    mesh->xmin = xmin;
    mesh->xmax = xmax;
    mesh->gamma = 5.0 / 3.0; // идеальный газ (задача Сода: gamma = 5/3)

    mesh->x   = alloc_zeroed(n_nodes);
    mesh->u   = alloc_zeroed(n_nodes);
    mesh->xc  = alloc_zeroed(n_cells);
    mesh->V   = alloc_zeroed(n_cells);
    mesh->rho = alloc_zeroed(n_cells);
    mesh->p   = alloc_zeroed(n_cells);
    mesh->e   = alloc_zeroed(n_cells);
    mesh->m   = alloc_zeroed(n_cells);

    if (!mesh->x || !mesh->u || !mesh->xc || !mesh->V ||
        !mesh->rho || !mesh->p || !mesh->e || !mesh->m) {
        free_all_arrays(mesh);
        return -1;
    }

    // Равномерное распределение узлов
    double dx = (xmax - xmin) / (double)n_cells;
    for (int i = 0; i < n_nodes; i++) {
        mesh->x[i] = xmin + dx * (double)i;
    }
    // Точные границы (без накопления ошибки округления)
    mesh->x[0] = xmin;
    mesh->x[n_nodes - 1] = xmax;

    mesh_update_derived(mesh);
    return 0;
}

// ============================================================
// mesh_update_derived — центры, объёмы, массы
// ============================================================
void mesh_update_derived(Mesh1D* mesh) {
    if (!mesh || mesh->n_cells < 1) return;

    for (int i = 0; i < mesh->n_cells; i++) {
        double xl = mesh->x[i];
        double xr = mesh->x[i + 1];
        mesh->xc[i] = 0.5 * (xl + xr);
        mesh->V[i] = xr - xl;          // в 1D S = 1: объём = длина ячейки
        mesh->m[i] = mesh->rho[i] * mesh->V[i];
    }
}

// ============================================================
// mesh_init_sod — начальные условия задачи Сода
// ============================================================
int mesh_init_sod(Mesh1D* mesh, int n_cells, double xmin, double xmax,
                  double x_discontinuity) {
    if (mesh_init(mesh, n_cells, xmin, xmax) != 0) return -1;

    const double rho_L = 1.0,   p_L = 1.0;
    const double rho_R = 0.125, p_R = 0.1;
    const double gamma = mesh->gamma;

    for (int i = 0; i < mesh->n_cells; i++) {
        // Ячейка относится к левой стороне, если её центр левее разрыва,
        // либо если разрыв лежит внутри этой ячейки (ячейка целиком слева).
        double xl = mesh->x[i];
        double xr = mesh->x[i + 1];
        int left_side;
        if (x_discontinuity > xl && x_discontinuity < xr) {
            left_side = 1; // разрыв внутри ячейки — считаем левым состоянием
        } else {
            left_side = (mesh->xc[i] < x_discontinuity);
        }

        mesh->rho[i] = left_side ? rho_L : rho_R;
        mesh->p[i]   = left_side ? p_L : p_R;
        // e = p / ((gamma - 1) * rho) — идеальный газ
        mesh->e[i] = mesh->p[i] / ((gamma - 1.0) * mesh->rho[i]);
    }
    // Узловые скорости равны нулю везде (calloc в mesh_init)

    mesh_update_derived(mesh);
    return 0;
}

// ============================================================
// mesh_free
// ============================================================
void mesh_free(Mesh1D* mesh) {
    free_all_arrays(mesh);
}
