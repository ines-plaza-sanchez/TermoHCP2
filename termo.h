/* termo.h -- TermoHPC II: definicion del problema, comun a todas las versiones
 *
 * Secuencial, OpenMP, MPI y CUDA incluyen este fichero, de modo que todas
 * usan el mismo tipo, las mismas constantes y el mismo calculo por fila.
 */
#ifndef TERMO_H
#define TERMO_H

#include <stddef.h>

/* --- precision: float por defecto, double recompilando con -DUSA_DOUBLE --
 * El tipo se declara UNA sola vez. Pasar a double es una opcion de
 * compilacion, no una busqueda y sustitucion por todo el codigo. */
#ifdef USA_DOUBLE
typedef double real;
#define REAL_EXP(x)  exp(x)
#define REAL_NOMBRE  "double"
#else
typedef float real;
#define REAL_EXP(x)  expf(x)
#define REAL_NOMBRE  "float"
#endif

/* --- definicion del problema --------------------------------------------- */
#define T_CALIENTE ((real)100.0)   /* borde superior                        */
#define T_AMBIENTE ((real)20.0)    /* resto de bordes y estado inicial       */
#define ARR_BETA   ((real)0.004)   /* pendiente de la exponencial (modo 1)   */
#define ARR_T0     ((real)20.0)    /* temperatura de referencia de k(T)      */

/* Rellena la fila GLOBAL gi de una malla de N columnas con su estado
 * inicial. Va por filas para que cada proceso de MPI pueda inicializar
 * solo las suyas y obtener el mismo estado que la version secuencial. */
void heat_init_fila(real *fila, int N, int gi);

/* Actualiza una fila interior completa (columnas 1..N-2) a partir de las
 * tres filas viejas: arr (i-1), cen (i) y aba (i+1).
 *   modo 0: media de los cuatro vecinos
 *   modo 1: media ponderada por la conductividad k(T) = exp(-beta (T - T0))
 * La comparten secuencial, OpenMP y MPI: cualquier diferencia entre ellas
 * solo puede venir del reparto. */
void heat_fila(real *dst, const real *arr, const real *cen,
               const real *aba, int N, int modo);

/* --- verificacion --------------------------------------------------------
 * La firma resume un campo en tres numeros, acumulados SIEMPRE en double
 * aunque el campo sea float. */
typedef struct { double suma; double norma2; double maxabs; } firma_t;

/* Pone la firma a cero (punto de partida de la acumulacion). */
void firma_inicia(firma_t *f);

/* Acumula n valores consecutivos de u en la firma f. Se puede llamar
 * varias veces (por ejemplo, fila a fila o banda a banda). La norma2 se
 * guarda como SUMA DE CUADRADOS mientras se acumula; firma_cierra hace la
 * raiz al final, para que se puedan sumar firmas parciales (MPI). */
void firma_acumula(firma_t *f, const real *u, size_t n);

/* Termina la firma: convierte la suma de cuadrados en norma euclidea. */
void firma_cierra(firma_t *f);

/* Error relativo de a respecto a la referencia b en cada componente;
 * devuelve el mayor de los tres. */
double firma_err(firma_t a, firma_t b);

/* 1 si las tres componentes de a coinciden con las de b con error
 * relativo <= tol; 0 si alguna no. */
int firma_ok(firma_t a, firma_t b, double tol);

#endif
