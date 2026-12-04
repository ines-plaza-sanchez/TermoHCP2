/* compara.c -- TermoHPC II: compara dos campos guardados por ./jacobi
 *
 * Uso:  ./compara referencia.bin otro.bin [tol_firma] [tol_campo]
 *   tol_firma  error relativo maximo admitido en la firma (def. 1e-5)
 *   tol_campo  diferencia maxima admitida casilla a casilla, en grados
 *              (def. 1e-3)
 * Los campos se guardan siempre en double, asi que se puede comparar una
 * version en float con otra en double (Ejercicios 1 y 2).
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "termo.h"

static double *lee(const char *nombre, int cab[3])
{
    FILE *f = fopen(nombre, "rb");
    if (!f) { perror(nombre); exit(1); }
    if (fread(cab, sizeof(int), 3, f) != 3) { fprintf(stderr, "%s: cabecera\n", nombre); exit(1); }
    size_t n = (size_t)cab[0] * cab[0];
    double *u = malloc(n * sizeof(double));
    if (!u || fread(u, sizeof(double), n, f) != n) { fprintf(stderr, "%s: datos\n", nombre); exit(1); }
    fclose(f);
    return u;
}

/* firma de un campo guardado en double (misma definicion que firma_acumula) */
static firma_t firma_d(const double *u, size_t n)
{
    firma_t f; firma_inicia(&f);
    for (size_t k = 0; k < n; k++) {
        f.suma += u[k]; f.norma2 += u[k] * u[k];
        if (fabs(u[k]) > f.maxabs) f.maxabs = fabs(u[k]);
    }
    firma_cierra(&f);
    return f;
}

int main(int argc, char **argv)
{
    if (argc < 3) { fprintf(stderr, "uso: %s ref.bin otro.bin [tol_firma] [tol_campo]\n", argv[0]); return 1; }
    double tol_f = (argc > 3) ? atof(argv[3]) : 1e-5;
    double tol_c = (argc > 4) ? atof(argv[4]) : 1e-3;
    int ca[3], cb[3];
    double *a = lee(argv[1], ca), *b = lee(argv[2], cb);
    if (ca[0] != cb[0] || ca[1] != cb[1] || ca[2] != cb[2]) {
        fprintf(stderr, "los campos no son del mismo problema (N, iter, modo)\n");
        return 1;
    }
    size_t n = (size_t)ca[0] * ca[0];
    double dmax = 0.0; size_t kmax = 0, distintas = 0;
    for (size_t k = 0; k < n; k++) {
        double d = fabs(a[k] - b[k]);
        if (d > 0.0) distintas++;
        if (d > dmax) { dmax = d; kmax = k; }
    }
    firma_t fa = firma_d(a, n), fb = firma_d(b, n);
    double ef = firma_err(fb, fa);
    printf("N=%d iter=%d modo=%d\n", ca[0], ca[1], ca[2]);
    printf("campo: max|dif| = %.3e grados en (%zu,%zu), casillas distintas = %zu de %zu -> %s (tol %.0e)\n",
           dmax, kmax / ca[0], kmax % ca[0], distintas, n, dmax <= tol_c ? "OK" : "FALLA", tol_c);
    printf("firma ref : suma=%.12e norma2=%.12e maxabs=%.12e\n", fa.suma, fa.norma2, fa.maxabs);
    printf("firma otro: suma=%.12e norma2=%.12e maxabs=%.12e\n", fb.suma, fb.norma2, fb.maxabs);
    printf("firma: error relativo maximo = %.3e -> %s (tol %.0e)\n", ef, ef <= tol_f ? "OK" : "FALLA", tol_f);
    free(a); free(b);
    return (dmax <= tol_c && ef <= tol_f) ? 0 : 2;
}
