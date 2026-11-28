#include "lagrange.h"
#include "eos.h"

extern void run_all_tests();
extern void print_test_results(FILE* f);
extern void run_eos_tests();
extern void print_eos_test_results(FILE* f);
extern void run_riemann_tests();
extern void print_riemann_test_results(FILE* f);
extern void run_mixed_cell_tests();
extern void print_mixed_cell_test_results(FILE* f);
extern void run_mesh_1d_tests();
extern void print_mesh_1d_test_results(FILE* f);

int main() {
    printf("Запуск тестов лагранжевого этапа...\n\n");
    run_all_tests();

    printf("\nЗапуск тестов EOS...\n\n");
    run_eos_tests();
    printf("\nЗапуск тестов решателя Римана...\n\n");
    run_riemann_tests();
    printf("\nЗапуск тестов Этапа 1...\n\n");
    run_mixed_cell_tests();
    printf("\nЗапуск тестов Модуля 1 (сетка mesh_1d)...\n\n");
    run_mesh_1d_tests();
    // Вывод на экран
    printf("\n");
    print_test_results(stdout);
    print_eos_test_results(stdout);
    print_riemann_test_results(stdout);
    print_mixed_cell_test_results(stdout);
    print_mesh_1d_test_results(stdout);

    // Запись в файл
    FILE* f = fopen("test_results.txt", "w");
    if (f) {
        print_test_results(f);
        print_eos_test_results(f);
        print_riemann_test_results(f);
        print_mixed_cell_test_results(f);
        print_mesh_1d_test_results(f);
        fclose(f);
        printf("\nРезультаты записаны в test_results.txt\n");
    } else {
        printf("\nОшибка: не удалось открыть test_results.txt для записи\n");
        return 1;
    }

    return 0;
}