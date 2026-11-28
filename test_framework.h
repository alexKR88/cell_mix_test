//
// Created by user on 27.11.2026.
//

#ifndef TEST_FRAMEWORK_H
#define TEST_FRAMEWORK_H

#include <stdio.h>
#include <string.h>

typedef struct {
    const char* name;
    int passed;
    char message[256];
} TestResult;

#define MAX_TESTS 50

// Все функции static — каждая единица трансляции получает свою копию
static TestResult tests[MAX_TESTS];
static int test_count = 0;

static void test_start(const char* name) {
    tests[test_count].name = name;
    tests[test_count].passed = 1;
    tests[test_count].message[0] = '\0';
}

static void test_pass(const char* msg) {
    strncpy(tests[test_count].message, msg, sizeof(tests[test_count].message) - 1);
    tests[test_count].message[sizeof(tests[test_count].message) - 1] = '\0';
}

static void test_fail(const char* msg) {
    tests[test_count].passed = 0;
    strncpy(tests[test_count].message, msg, sizeof(tests[test_count].message) - 1);
    tests[test_count].message[sizeof(tests[test_count].message) - 1] = '\0';
}

static void test_end() {
    test_count++;
}

static void print_test_results(FILE* f, const char* title) {
    fprintf(f, "\n========================================\n");
    fprintf(f, "%s\n", title);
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

#endif // TEST_FRAMEWORK_H
