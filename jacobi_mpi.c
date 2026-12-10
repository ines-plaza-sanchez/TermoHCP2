
/* jacobi_mpi.c -- TermoHPC II: Ejercicio 3
 *
 * Descomposicion 1D del dominio mediante bandas de filas.
 * Intercambio de halos y calculo de la firma global.
 *
 * Uso:
 * mpirun -np P ./jacobi_mpi_f N iter modo reps
 *                         [campo.bin] [solape]
 *
 * solape = 0: comunicacion bloqueante (por defecto)
 * solape = 1: comunicacion no bloqueante (reto)
 */

#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include "termo.h"

#ifdef USA_DOUBLE
#define MPI_REAL_T MPI_DOUBLE
#else
#define MPI_REAL_T MPI_FLOAT
#endif

/* Inicializa las dos mallas locales */
static void inicializa(real *u, real *v,
                       int N, int filas, int inicio)
{
    size_t bytes = (size_t)(filas + 2) * N * sizeof(real);

    memset(u, 0, bytes);
    memset(v, 0, bytes);

    for (int i = 1; i <= filas; i++) {
        int gi = inicio + i - 1;

        heat_init_fila(&u[(size_t)i * N], N, gi);
        heat_init_fila(&v[(size_t)i * N], N, gi);
    }
}

/* Actualiza una fila propia si no es un borde global */
static void calcula_fila(real *u, real *v,
                         int N, int i,
                         int inicio, int modo)
{
    int gi = inicio + i - 1;

    if (gi == 0 || gi == N - 1)
        return;

    heat_fila(&v[(size_t)i * N],
              &u[(size_t)(i - 1) * N],
              &u[(size_t)i * N],
              &u[(size_t)(i + 1) * N],
              N, modo);
}

/* Intercambio de halos mediante MPI_Sendrecv */
static void paso_bloqueante(
    real *u, real *v, int N, int filas,
    int inicio, int modo, int arriba,
    int abajo, double *t_com)
{
    double t0 = MPI_Wtime();

    /* Enviamos la primera fila propia hacia arriba
       y recibimos el halo inferior. */
    MPI_Sendrecv(
        &u[N], N, MPI_REAL_T, arriba, 0,
        &u[(size_t)(filas + 1) * N],
        N, MPI_REAL_T, abajo, 0,
        MPI_COMM_WORLD, MPI_STATUS_IGNORE
    );

    /* Enviamos la ultima fila propia hacia abajo
       y recibimos el halo superior. */
    MPI_Sendrecv(
        &u[(size_t)filas * N],
        N, MPI_REAL_T, abajo, 1,
        &u[0], N, MPI_REAL_T, arriba, 1,
        MPI_COMM_WORLD, MPI_STATUS_IGNORE
    );

    *t_com += MPI_Wtime() - t0;

    /* Calculamos todas las filas propias */
    for (int i = 1; i <= filas; i++) {
        calcula_fila(u, v, N, i, inicio, modo);
    }
}

/* Reto: solapamiento de comunicacion y calculo */
static void paso_solapado(
    real *u, real *v, int N, int filas,
    int inicio, int modo, int arriba,
    int abajo, double *t_com)
{
    MPI_Request peticiones[4];

    double t0 = MPI_Wtime();

    /* Recepcion del halo superior */
    MPI_Irecv(
        &u[0], N, MPI_REAL_T,
        arriba, 1, MPI_COMM_WORLD,
        &peticiones[0]
    );

    /* Recepcion del halo inferior */
    MPI_Irecv(
        &u[(size_t)(filas + 1) * N],
        N, MPI_REAL_T, abajo, 0,
        MPI_COMM_WORLD, &peticiones[1]
    );

    /* Envio de la primera fila propia */
    MPI_Isend(
        &u[N], N, MPI_REAL_T,
        arriba, 0, MPI_COMM_WORLD,
        &peticiones[2]
    );

    /* Envio de la ultima fila propia */
    MPI_Isend(
        &u[(size_t)filas * N],
        N, MPI_REAL_T, abajo, 1,
        MPI_COMM_WORLD, &peticiones[3]
    );

    *t_com += MPI_Wtime() - t0;

    /* Calculamos las filas interiores mientras
       se realizan las comunicaciones. */
    for (int i = 2; i < filas; i++) {
        calcula_fila(u, v, N, i, inicio, modo);
    }

    /* Esperamos a que terminen las comunicaciones */
    t0 = MPI_Wtime();

    MPI_Waitall(4, peticiones, MPI_STATUSES_IGNORE);

    *t_com += MPI_Wtime() - t0;

    /* Calculamos las filas que dependen de los halos */
    calcula_fila(u, v, N, 1, inicio, modo);

    if (filas > 1) {
        calcula_fila(u, v, N, filas, inicio, modo);
    }
}

/* Guarda el campo en el mismo formato que jacobi.c */
static void guarda_campo(const char *nombre,
                         const real *u,
                         int N, int iter, int modo)
{
    FILE *f = fopen(nombre, "wb");

    if (!f) {
        perror(nombre);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    int cab[3] = {N, iter, modo};

    if (fwrite(cab, sizeof(int), 3, f) != 3) {
        fprintf(stderr, "Error al guardar cabecera\n");
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    /* El campo se guarda siempre en double */
    for (size_t k = 0; k < (size_t)N * N; k++) {
        double x = (double)u[k];

        if (fwrite(&x, sizeof(double), 1, f) != 1) {
            fprintf(stderr, "Error al guardar campo\n");
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
    }

    if (fclose(f) != 0) {
        perror(nombre);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
}

int main(int argc, char **argv)
{
    /* Inicializacion de MPI */
    MPI_Init(&argc, &argv);

    int rank, P;

    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &P);

    /* Lectura de argumentos */
    if (argc < 5) {
        if (rank == 0) {
            fprintf(stderr,
                "Uso: %s N iter modo reps "
                "[campo.bin] [solape]\n", argv[0]);
        }

        MPI_Finalize();
        return 1;
    }

    int N = atoi(argv[1]);
    int iter = atoi(argv[2]);
    int modo = atoi(argv[3]);
    int reps = atoi(argv[4]);

    const char *salida = argc > 5 ? argv[5] : NULL;

    int solape = argc > 6 ? atoi(argv[6]) : 0;

    if (salida && strcmp(salida, "-") == 0)
        salida = NULL;

    /* Comprobacion de argumentos */
    if (N < 3 || iter < 0 || reps < 1 ||
        P > N || (modo != 0 && modo != 1) ||
        (solape != 0 && solape != 1)) {

        if (rank == 0)
            fprintf(stderr, "Argumentos no validos\n");

        MPI_Finalize();
        return 1;
    }

    /* 1. Reparto equilibrado de filas */
    int base = N / P;
    int resto = N % P;

    int filas = base + (rank < resto ? 1 : 0);

    int inicio = rank * base +
                 (rank < resto ? rank : resto);

    /* 2. Identificacion de procesos vecinos */
    int arriba = rank == 0
               ? MPI_PROC_NULL : rank - 1;

    int abajo = rank == P - 1
              ? MPI_PROC_NULL : rank + 1;

    /* 3. Reserva de memoria:
       filas propias + dos filas fantasma */
    size_t celdas = ((size_t)filas + 2) * N;

    real *u = malloc(celdas * sizeof(real));
    real *v = malloc(celdas * sizeof(real));

    if (!u || !v) {
        fprintf(stderr,
                "Proceso %d: sin memoria\n", rank);

        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    double t_min = 1e300;
    double t_suma = 0.0;

    double com_mejor = 0.0;
    double porcentaje_suma = 0.0;

    real *res = NULL;

    /* 4. Repeticiones de la simulacion */
    for (int r = 0; r < reps; r++) {

        /* Cada repeticion parte del estado inicial */
        inicializa(u, v, N, filas, inicio);

        double t_com = 0.0;

        /* Sincronizacion antes de medir */
        MPI_Barrier(MPI_COMM_WORLD);

        double t0 = MPI_Wtime();

        /* Iteraciones de Jacobi */
        for (int t = 0; t < iter; t++) {

            if (P == 1) {

                /* Con un proceso no hay comunicacion */
                for (int i = 1; i <= filas; i++) {
                    calcula_fila(u, v, N, i,
                                 inicio, modo);
                }

            } else if (solape == 0) {

                paso_bloqueante(
                    u, v, N, filas, inicio,
                    modo, arriba, abajo, &t_com
                );

            } else {

                paso_solapado(
                    u, v, N, filas, inicio,
                    modo, arriba, abajo, &t_com
                );
            }

            /* Intercambio de las dos mallas */
            real *tmp = u;
            u = v;
            v = tmp;
        }

        double dt = MPI_Wtime() - t0;

        res = u;

        /* Obtenemos el tiempo del proceso mas lento */
        struct {
            double tiempo;
            int rank;
        } local, global;

        local.tiempo = dt;
        local.rank = rank;

        MPI_Allreduce(
            &local, &global, 1,
            MPI_DOUBLE_INT, MPI_MAXLOC,
            MPI_COMM_WORLD
        );

        /* Tiempo de comunicacion del proceso critico */
        double com_critico = t_com;

        MPI_Bcast(
            &com_critico, 1, MPI_DOUBLE,
            global.rank, MPI_COMM_WORLD
        );

        double dtmax = global.tiempo;

        /* Guardamos la mejor repeticion */
        if (dtmax < t_min) {
            t_min = dtmax;
            com_mejor = com_critico;
        }

        t_suma += dtmax;

        if (dtmax > 0.0)
            porcentaje_suma +=
                100.0 * com_critico / dtmax;
    }

    /* 5. Calculo de la firma local.
       No se incluyen las filas fantasma. */
    firma_t f_local, f_global;

    firma_inicia(&f_local);

    firma_acumula(
        &f_local,
        &res[N],
        (size_t)filas * N
    );

    /* 6. Calculo de la firma global */

    /* Suma de temperaturas */
    MPI_Reduce(
        &f_local.suma, &f_global.suma,
        1, MPI_DOUBLE, MPI_SUM,
        0, MPI_COMM_WORLD
    );

    /* Suma de cuadrados */
    MPI_Reduce(
        &f_local.norma2, &f_global.norma2,
        1, MPI_DOUBLE, MPI_SUM,
        0, MPI_COMM_WORLD
    );

    /* Maximo absoluto */
    MPI_Reduce(
        &f_local.maxabs, &f_global.maxabs,
        1, MPI_DOUBLE, MPI_MAX,
        0, MPI_COMM_WORLD
    );

    /* 7. Mostrar resultados desde el proceso 0 */
    if (rank == 0) {

        /* Raiz cuadrada de la suma de cuadrados */
        firma_cierra(&f_global);

        double porcentaje = t_min > 0.0
            ? 100.0 * com_mejor / t_min : 0.0;

        double actualizaciones =
            (double)(N - 2) * (N - 2) * iter;

        double memoria =
            2.0 * N * ((double)N + 2.0 * P)
            * sizeof(real) / (1024.0 * 1024.0);

        printf(
            "version=mpi prec=%s N=%d iter=%d "
            "modo=%d procesos=%d reps=%d solape=%d "
            "t_min=%.6f t_media=%.6f "
            "t_com=%.6f t_calc=%.6f "
            "pct_com=%.4f pct_com_media=%.4f "
            "ns_celda=%.4f mem_mb=%.1f "
            "suma=%.12e norma2=%.12e maxabs=%.12e\n",
            REAL_NOMBRE, N, iter,
            modo, P, reps, solape,
            t_min, t_suma / reps,
            com_mejor, t_min - com_mejor,
            porcentaje, porcentaje_suma / reps,
            actualizaciones > 0
                ? 1e9 * t_min / actualizaciones : 0.0,
            memoria,
            f_global.suma,
            f_global.norma2,
            f_global.maxabs
        );

        fflush(stdout);
    }

    /* 8. Reconstruccion opcional de la matriz global.
       Se realiza fuera de las mediciones de tiempo. */
    if (salida || N <= 16) {

        if ((size_t)N * N > INT_MAX) {

            if (rank == 0)
                fprintf(stderr,
                        "Malla demasiado grande para Gatherv\n");

            MPI_Abort(MPI_COMM_WORLD, 1);
        }

        real *campo = NULL;
        int *counts = NULL;
        int *displs = NULL;

        if (rank == 0) {

            campo = malloc(
                (size_t)N * N * sizeof(real)
            );

            counts = malloc(P * sizeof(int));
            displs = malloc(P * sizeof(int));

            if (!campo || !counts || !displs)
                MPI_Abort(MPI_COMM_WORLD, 1);

            /* Numero de elementos y desplazamiento
               de cada proceso */
            for (int p = 0; p < P; p++) {

                int fp = base + (p < resto ? 1 : 0);

                int ip = p * base +
                         (p < resto ? p : resto);

                counts[p] = fp * N;
                displs[p] = ip * N;
            }
        }

        /* Reunimos las filas propias en el proceso 0 */
        MPI_Gatherv(
            &res[N], filas * N, MPI_REAL_T,
            campo, counts, displs, MPI_REAL_T,
            0, MPI_COMM_WORLD
        );

        if (rank == 0) {

            /* Mostramos las matrices pequenas */
            if (N <= 16) {

                for (int i = 0; i < N; i++) {

                    for (int j = 0; j < N; j++) {

                        printf("%9.5f ",
                            (double)campo[(size_t)i * N + j]);
                    }

                    printf("\n");
                }
            }

            /* Guardamos el campo si se ha solicitado */
            if (salida)
                guarda_campo(salida, campo, N, iter, modo);

            free(campo);
            free(counts);
            free(displs);
        }
    }

    /* 9. Liberacion de memoria */
    free(u);
    free(v);

    /* Finalizacion de MPI */
    MPI_Finalize();

    return 0;
}
