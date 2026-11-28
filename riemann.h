//
// Created by user on 27.11.2026.
//

#ifndef RIEMANN_H
#define RIEMANN_H

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

// ============================================================
// РЕЗУЛЬТАТ РИМАНА
// ============================================================
typedef struct {
    double p_star;   // давление на контакте
    double u_star;   // скорость контакта (нормальная)
} RiemannResult;

// ============================================================
// РЕШАТЕЛИ
// ============================================================

// Акустическое приближение (линеаризованное, для любых EOS)
RiemannResult riemann_acoustic(double rhoL, double pL, double uL, double cL,
                               double rhoR, double pR, double uR, double cR);

// HLLC (нелинейный, для идеального газа)
RiemannResult riemann_hllc(double rhoL, double pL, double uL, double cL, double gammaL,
                           double rhoR, double pR, double uR, double cR, double gammaR);

// Точный решатель (итерации Ньютона, для идеального газа)
RiemannResult riemann_exact(double rhoL, double pL, double uL, double cL, double gammaL,
                            double rhoR, double pR, double uR, double cR, double gammaR);

#endif // RIEMANN_H
