/* termo.c -- TermoHPC II: calculo por fila, inicializacion y firma */
#include <math.h>
#include "termo.h"

void heat_init_fila(real *fila, int N, int gi)
{
    /* La fila 0 es el borde caliente (esquinas incluidas). El resto de la
     * placa, bordes laterales e inferior incluidos, arranca a 20 grados. */
    real valor = (gi == 0) ? T_CALIENTE : T_AMBIENTE;
    for (int j = 0; j < N; j++) fila[j] = valor;
}

void heat_fila(real *dst, const real *arr, const real *cen,
               const real *aba, int N, int modo)
{
    if (modo == 0) {
        /* modo 0: la media de los cuatro vecinos viejos.
         * El orden de la suma (arr, aba, izq, der) es fijo en todas las
         * versiones, incluida la GPU, para que el resultado sea bit a bit. */
        for (int j = 1; j < N - 1; j++)
            dst[j] = (arr[j] + aba[j] + cen[j - 1] + cen[j + 1]) * (real)0.25;
    } else {
        /* modo 1: media ponderada por k(T) = exp(-beta (T - T0)).
         * Cada k se calcula UNA vez por vecino y se reutiliza en el
         * numerador y en el denominador: cuatro exponenciales, no ocho. */
        for (int j = 1; j < N - 1; j++) {
            real ua = arr[j], ub = aba[j], ui = cen[j - 1], ud = cen[j + 1];
            real ka = REAL_EXP(-ARR_BETA * (ua - ARR_T0));
            real kb = REAL_EXP(-ARR_BETA * (ub - ARR_T0));
            real ki = REAL_EXP(-ARR_BETA * (ui - ARR_T0));
            real kd = REAL_EXP(-ARR_BETA * (ud - ARR_T0));
            real num = ka * ua + kb * ub + ki * ui + kd * ud;
            real den = ka + kb + ki + kd;
            dst[j] = num / den;
        }
    }
}

void firma_inicia(firma_t *f)
{
    f->suma = 0.0; f->norma2 = 0.0; f->maxabs = 0.0;
}

void firma_acumula(firma_t *f, const real *u, size_t n)
{
    /* Todo se acumula en double: sumar millones de floats en float
     * introduce mas error que la diferencia que queremos detectar. */
    for (size_t k = 0; k < n; k++) {
        double x = (double)u[k];
        f->suma   += x;
        f->norma2 += x * x;              /* suma de cuadrados, raiz al final */
        if (fabs(x) > f->maxabs) f->maxabs = fabs(x);
    }
}

void firma_cierra(firma_t *f)
{
    f->norma2 = sqrt(f->norma2);
}

static double err_rel(double a, double b)
{
    double den = fabs(b) > 1e-300 ? fabs(b) : 1.0;
    return fabs(a - b) / den;
}

double firma_err(firma_t a, firma_t b)
{
    double e1 = err_rel(a.suma, b.suma);
    double e2 = err_rel(a.norma2, b.norma2);
    double e3 = err_rel(a.maxabs, b.maxabs);
    double e = e1 > e2 ? e1 : e2;
    return e > e3 ? e : e3;
}

int firma_ok(firma_t a, firma_t b, double tol)
{
    return firma_err(a, b) <= tol;
}
