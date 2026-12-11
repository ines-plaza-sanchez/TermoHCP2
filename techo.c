/* techo.c -- TermoHPC II (Ejercicio 5): techo real de escalado en registros
 *
 * Bucle puramente aritmetico en float sobre registros (sin tocar memoria ni
 * sincronizar dentro del bucle), escalado de 1 a P hilos con OpenMP.
 *
 * Uso:  ./techo hilos reps [millones_iters]
 *   hilos           numero de hilos OpenMP
 *   reps            repeticiones; se publica el minimo y la media
 *   millones_iters  trabajo total fijo en millones de iteraciones (def. 2000)
 */
#include <stdio.h>
#include <stdlib.h>
#include <omp.h>

#define LANES 16

int main(int argc, char **argv)
{
    if (argc < 3) {
        fprintf(stderr, "uso: %s hilos reps [millones_iters]\n", argv[0]);
        return 1;
    }
    int hilos_ped = atoi(argv[1]);
    int reps = atoi(argv[2]);
    long millones = (argc > 3) ? atol(argv[3]) : 2000L;
    if (hilos_ped < 1 || reps < 1 || millones < 1) {
        fprintf(stderr, "argumentos no validos\n");
        return 1;
    }

    long total_iters = millones * 1000000L;
    omp_set_dynamic(0);
    omp_set_num_threads(hilos_ped);

    int hilos = 1;
    #pragma omp parallel
    {
        #pragma omp single
        hilos = omp_get_num_threads();
    }

    /* volatile fuera del bucle: impide plegado en compilacion sin tocar RAM dentro */
    volatile float v_mul = -0.999999f;
    volatile float v_add =  1.999999f;
    const float mul = v_mul;
    const float add = v_add;

    double t_min = 1e300, t_suma = 0.0, checksum = 0.0;

    for (int rep = 0; rep < reps; rep++) {
        double acc = 0.0;
        double t0 = omp_get_wtime();

        #pragma omp parallel reduction(+:acc)
        {
            int tid = omp_get_thread_num();
            int nth = omp_get_num_threads();
            long base = total_iters / nth;
            long sobran = total_iters % nth;
            long mis_iters = base + (tid < sobran ? 1 : 0);

            float r[LANES];
            for (int j = 0; j < LANES; j++)
                r[j] = 1.0f + 0.001f * (float)((tid + j) % 17);

            for (long i = 0; i < mis_iters; i++) {
                for (int j = 0; j < LANES; j++)
                    r[j] = r[j] * mul + add; /* 2 FLOP por lane */
            }

            double local = 0.0;
            for (int j = 0; j < LANES; j++) local += (double)r[j];
            acc += local;
        }

        double dt = omp_get_wtime() - t0;
        if (dt < t_min) t_min = dt;
        t_suma += dt;
        checksum = acc;
    }

    double gflops = (2.0 * (double)LANES * (double)total_iters) / (t_min * 1e9);
    printf("version=techo prec=float hilos=%d reps=%d iters_m=%ld "
           "t_min=%.6f t_media=%.6f gflops=%.2f checksum=%.6f\n",
           hilos, reps, millones, t_min, t_suma / reps, gflops, checksum);
    return 0;
}
