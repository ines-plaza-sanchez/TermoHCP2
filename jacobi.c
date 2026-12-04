/* jacobi.c -- TermoHPC II: referencia secuencial y version OpenMP
 *
 * El MISMO fuente da las dos versiones:
 *   sin -fopenmp  -> referencia secuencial (reloj clock_gettime)
 *   con -fopenmp  -> version OpenMP        (reloj omp_get_wtime)
 * y, con -DUSA_DOUBLE, las dos en precision doble.
 *
 * Uso:  ./jacobi N iter modo reps [fichero_campo]
 *   N      lado de la malla (bordes incluidos)
 *   iter   numero de iteraciones de Jacobi
 *   modo   0 = media lisa, 1 = conductividad variable
 *   reps   repeticiones; se publica el minimo y la media
 *   fichero_campo (opcional) guarda el campo final en double para
 *          compararlo con otra version con ./compara
 * Si N <= 16 imprime ademas el campo final (caso trivial).
 */
#define _POSIX_C_SOURCE 199309L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "termo.h"
#ifdef _OPENMP
#include <omp.h>
#endif

static double reloj(void)
{
#ifdef _OPENMP
    return omp_get_wtime();
#else
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);   /* tiempo real, no tiempo de CPU */
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
#endif
}

/* Estado inicial en las DOS mallas: asi los bordes, que nunca se
 * actualizan, son correctos en la que se lea en cada iteracion. */
static void inicializa(real *u, real *v, int N)
{
    for (int i = 0; i < N; i++) {
        heat_init_fila(&u[(size_t)i * N], N, i);
        heat_init_fila(&v[(size_t)i * N], N, i);
    }
}

/* Las iteraciones de Jacobi. Devuelve el puntero a la malla con el
 * resultado final (tras cada iteracion se intercambian los punteros). */
static real *jacobi(real *u, real *v, int N, int iter, int modo)
{
    for (int t = 0; t < iter; t++) {
#ifdef _OPENMP
        #pragma omp parallel for schedule(static)
#endif
        for (int i = 1; i < N - 1; i++)
            heat_fila(&v[(size_t)i * N], &u[(size_t)(i - 1) * N],
                      &u[(size_t)i * N], &u[(size_t)(i + 1) * N], N, modo);
        real *tmp = u; u = v; v = tmp;   /* la nueva pasa a ser la vieja */
    }
    return u;
}

static void guarda_campo(const char *nombre, const real *u, int N, int iter, int modo)
{
    FILE *f = fopen(nombre, "wb");
    if (!f) { perror(nombre); exit(1); }
    int cab[3] = { N, iter, modo };
    fwrite(cab, sizeof(int), 3, f);
    for (size_t k = 0; k < (size_t)N * N; k++) {
        double x = (double)u[k];           /* siempre en double en disco */
        fwrite(&x, sizeof(double), 1, f);
    }
    fclose(f);
}

int main(int argc, char **argv)
{
    if (argc < 5) {
        fprintf(stderr, "uso: %s N iter modo reps [fichero_campo]\n", argv[0]);
        return 1;
    }
    int N = atoi(argv[1]), iter = atoi(argv[2]), modo = atoi(argv[3]), reps = atoi(argv[4]);
    const char *salida = (argc > 5) ? argv[5] : NULL;
    if (N < 3 || iter < 0 || (modo != 0 && modo != 1) || reps < 1) {
        fprintf(stderr, "argumentos no validos\n");
        return 1;
    }

    size_t celdas = (size_t)N * N;
    real *u = malloc(celdas * sizeof(real));
    real *v = malloc(celdas * sizeof(real));
    if (!u || !v) { fprintf(stderr, "sin memoria para N = %d\n", N); return 1; }

    int hilos = 1;
#ifdef _OPENMP
    omp_set_dynamic(0);
    #pragma omp parallel
    {
        #pragma omp single
        hilos = omp_get_num_threads();       /* los hilos REALES */
    }
    const char *version = "omp";
#else
    const char *version = "seq";
#endif

    double t_min = 1e300, t_suma = 0.0;
    real *res = NULL;
    for (int r = 0; r < reps; r++) {
        /* Cada repeticion arranca de la condicion inicial: si no, la
         * segunda continuaria donde acabo la primera (el arnes que miente).
         * La inicializacion queda fuera del cronometro. */
        inicializa(u, v, N);
        double t0 = reloj();
        res = jacobi(u, v, N, iter, modo);
        double dt = reloj() - t0;
        if (dt < t_min) t_min = dt;
        t_suma += dt;
    }

    firma_t f;
    firma_inicia(&f);
    firma_acumula(&f, res, celdas);
    firma_cierra(&f);

    double actualizaciones = (double)(N - 2) * (N - 2) * iter;
    printf("version=%s prec=%s N=%d iter=%d modo=%d hilos=%d reps=%d "
           "t_min=%.6f t_media=%.6f ns_celda=%.4f mem_mb=%.1f "
           "suma=%.12e norma2=%.12e maxabs=%.12e\n",
           version, REAL_NOMBRE, N, iter, modo, hilos, reps,
           t_min, t_suma / reps,
           actualizaciones > 0 ? 1e9 * t_min / actualizaciones : 0.0,
           2.0 * celdas * sizeof(real) / (1024.0 * 1024.0),
           f.suma, f.norma2, f.maxabs);

    if (N <= 16) {                          /* caso trivial: el campo entero */
        for (int i = 0; i < N; i++) {
            for (int j = 0; j < N; j++) printf("%9.5f ", (double)res[(size_t)i * N + j]);
            printf("\n");
        }
    }
    if (salida) guarda_campo(salida, res, N, iter, modo);

    free(u); free(v);
    return 0;
}
