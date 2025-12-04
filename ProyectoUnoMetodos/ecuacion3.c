// 7_sistema_edos.c
// Sistema de EDOs: dx/dt = y, dy/dt = -x

#include <stdio.h>
#include <math.h>
#include <stdlib.h>

// ============================================================================
// ============================================================================
#define F1(x,y)             (y)                          // dx/dt = y
#define F2(x,y)             (-(x))                       // dy/dt = -x
#define T_INICIAL           0.0                          // t inicial
#define T_FINAL             10.0                         // t final
#define X_INICIAL           1.0                          // x(t₀)
#define Y_INICIAL           0.0                          // y(t₀)
#define PASO_H              0.05                         // Paso de integración
#define NOMBRE_GRAFICO1     "sistema_temporal.png"       // Gráfico temporal
#define NOMBRE_GRAFICO2     "sistema_fase.png"           // Gráfico de fase
#define ANCHO_GRAFICO       800                          // Ancho en píxeles
#define ALTO_GRAFICO        600                          // Alto en píxeles
// ============================================================================
// ============================================================================


// ============================================================================
// FUNCIÓN RUNGE-KUTTA 4 PARA SISTEMAS DE 2 EDOs
// ============================================================================
void rk4_sistema2(double t, double *x, double *y, double h) {
    double k1_x = F1(*x, *y);
    double k1_y = F2(*x, *y);
    
    double x2 = *x + h*k1_x/2;
    double y2 = *y + h*k1_y/2;
    double k2_x = F1(x2, y2);
    double k2_y = F2(x2, y2);
    
    double x3 = *x + h*k2_x/2;
    double y3 = *y + h*k2_y/2;
    double k3_x = F1(x3, y3);
    double k3_y = F2(x3, y3);
    
    double x4 = *x + h*k3_x;
    double y4 = *y + h*k3_y;
    double k4_x = F1(x4, y4);
    double k4_y = F2(x4, y4);
    
    *x = *x + h*(k1_x + 2*k2_x + 2*k3_x + k4_x)/6;
    *y = *y + h*(k1_y + 2*k2_y + 2*k3_y + k4_y)/6;
}

int main() {
    double t = T_INICIAL, x = X_INICIAL, y = Y_INICIAL;
    int iter = 0;
    
    // ============================================================================
    // CONFIGURACIÓN DE ARCHIVOS
    // ============================================================================
    FILE *datos_fase = fopen("sistema_fase.dat", "w");
    FILE *datos_x = fopen("sistema_x.dat", "w");
    FILE *datos_y = fopen("sistema_y.dat", "w");
    FILE *script_gp1 = fopen("sistema_temporal.gp", "w");
    FILE *script_gp2 = fopen("sistema_fase_plot.gp", "w");
    
    // ============================================================================
    // INFORMACIÓN EN CONSOLA
    // ============================================================================
    printf("╔═══════════════════════════════════════════════════════════════╗\n");
    printf("║           SISTEMA DE ECUACIONES DIFERENCIALES                ║\n");
    printf("╚═══════════════════════════════════════════════════════════════╝\n\n");
    
    printf("CONFIGURACIÓN:\n");
    printf("  Ecuaciones:      dx/dt = y\n");
    printf("                   dy/dt = -x\n");
    printf("  Condiciones:     x(%.1f) = %.1f, y(%.1f) = %.1f\n", 
           T_INICIAL, X_INICIAL, T_INICIAL, Y_INICIAL);
    printf("  Intervalo:       t ∈ [%.1f, %.1f]\n", T_INICIAL, T_FINAL);
    printf("  Paso h:          %.3f\n\n", PASO_H);
    
    printf("PROCESO DE CÁLCULO (Runge-Kutta 4):\n");
    printf("┌──────┬────────┬───────────┬───────────┬───────────┐\n");
    printf("│ Iter │   t    │   x(t)    │   y(t)    │ Energía   │\n");
    printf("├──────┼────────┼───────────┼───────────┼───────────┤\n");
    
    // ============================================================================
    // MÉTODO RUNGE-KUTTA 4
    // ============================================================================
    while (t <= T_FINAL + PASO_H/2) {
        double energia = x*x + y*y;  // E = x² + y² (se conserva)
        
        // Mostrar cada 40 pasos para no saturar consola
        if (iter % 40 == 0) {
            printf("│ %4d │ %6.2f │ %9.5f │ %9.5f │ %9.5f │\n", 
                   iter, t, x, y, energia);
        }
        
        // Guardar en archivos
        fprintf(datos_fase, "%.6f %.6f\n", x, y);
        fprintf(datos_x, "%.6f %.6f\n", t, x);
        fprintf(datos_y, "%.6f %.6f\n", t, y);
        
        // Último punto
        if (t >= T_FINAL) break;
        
        // Calcular siguiente punto con RK4
        rk4_sistema2(t, &x, &y, PASO_H);
        t += PASO_H;
        iter++;
    }
    
    printf("├──────┴────────┴───────────┴───────────┴───────────┤\n");
    printf("│ ✓ CÁLCULO COMPLETADO (%d iteraciones)             │\n", iter);
    printf("└───────────────────────────────────────────────────┘\n\n");
    
    fclose(datos_fase);
    fclose(datos_x);
    fclose(datos_y);
    
    // ============================================================================
    // CREAR SCRIPTS GNUPLOT (2 gráficos separados)
    // ============================================================================
    
    // Script 1: Evolución temporal
    fprintf(script_gp1, "# Script para evolución temporal\n");
    fprintf(script_gp1, "set terminal pngcairo size %d,%d enhanced font 'Arial,10'\n", 
            ANCHO_GRAFICO, ALTO_GRAFICO);
    fprintf(script_gp1, "set output '%s'\n", NOMBRE_GRAFICO1);
    fprintf(script_gp1, "set title 'Evolución temporal: dx/dt = y, dy/dt = -x'\n");
    fprintf(script_gp1, "set xlabel 'Tiempo t'\n");
    fprintf(script_gp1, "set ylabel 'x(t), y(t)'\n");
    fprintf(script_gp1, "set grid\n");
    fprintf(script_gp1, "set key top right box\n");
    fprintf(script_gp1, "set xrange [%f:%f]\n", T_INICIAL, T_FINAL);
    
    fprintf(script_gp1, "plot 'sistema_x.dat' w l lw 2 lc rgb '#0066CC' title 'x(t)', \\\n");
    fprintf(script_gp1, "     'sistema_y.dat' w l lw 2 lc rgb '#FF3333' title 'y(t)', \\\n");
    fprintf(script_gp1, "     cos(x) w l lw 1 lc rgb '#0066CC' dt 2 title 'cos(t) (exacta)', \\\n");
    fprintf(script_gp1, "     -sin(x) w l lw 1 lc rgb '#FF3333' dt 2 title '-sin(t) (exacta)'\n");
    
    fclose(script_gp1);
    
    // Script 2: Plano de fase
    fprintf(script_gp2, "# Script para plano de fase\n");
    fprintf(script_gp2, "set terminal pngcairo size %d,%d enhanced font 'Arial,10'\n", 
            ANCHO_GRAFICO, ALTO_GRAFICO);
    fprintf(script_gp2, "set output '%s'\n", NOMBRE_GRAFICO2);
    fprintf(script_gp2, "set title 'Plano de fase: x vs y'\n");
    fprintf(script_gp2, "set xlabel 'x(t)'\n");
    fprintf(script_gp2, "set ylabel 'y(t)'\n");
    fprintf(script_gp2, "set grid\n");
    fprintf(script_gp2, "set key off\n");
    fprintf(script_gp2, "set size ratio -1\n");
    fprintf(script_gp2, "set xrange [-1.2:1.2]\n");
    fprintf(script_gp2, "set yrange [-1.2:1.2]\n");
    
    fprintf(script_gp2, "plot 'sistema_fase.dat' w l lw 1.5 lc rgb '#00AA00' title 'Trayectoria', \\\n");
    fprintf(script_gp2, "     cos(t), sin(t) w l lw 1 lc rgb '#000000' dt 2 title 'Círculo exacto'\n");
    
    fclose(script_gp2);
    
    // ============================================================================
    // EJECUTAR GNUPLOT AUTOMÁTICAMENTE
    // ============================================================================
    printf("GENERANDO GRÁFICOS...\n");
    printf("─────────────────────────────────────────────────────────────\n");
    
    int resultado1 = system("gnuplot sistema_temporal.gp");
    int resultado2 = system("gnuplot sistema_fase_plot.gp");
    
    if (resultado1 == 0 && resultado2 == 0) {
        printf("✓ Gráficos generados exitosamente:\n");
        printf("  • %s (evolución temporal)\n", NOMBRE_GRAFICO1);
        printf("  • %s (plano de fase)\n", NOMBRE_GRAFICO2);
    } else {
        printf("⚠ Algunos gráficos no se pudieron generar\n");
        printf("  Para generarlos manualmente ejecute:\n");
        printf("    gnuplot sistema_temporal.gp\n");
        printf("    gnuplot sistema_fase_plot.gp\n");
    }
    
    // ============================================================================
    // ANÁLISIS DE RESULTADOS Y CONSERVACIÓN
    // ============================================================================
    printf("\nANÁLISIS DE RESULTADOS:\n");
    printf("─────────────────────────────────────────────────────────────\n");
    
    double energia_inicial = X_INICIAL*X_INICIAL + Y_INICIAL*Y_INICIAL;
    double energia_final = x*x + y*y;
    double error_energia = fabs(energia_final - energia_inicial);
    
    // Calcular errores respecto a solución exacta
    double error_x_max = 0.0, error_y_max = 0.0;
    double x_exacto, y_exacto;
    
    // Releer archivos para análisis
    FILE *x_file = fopen("sistema_x.dat", "r");
    FILE *y_file = fopen("sistema_y.dat", "r");
    
    double t_val, x_val, y_val;
    int puntos = 0;
    
    while (fscanf(x_file, "%lf %lf", &t_val, &x_val) == 2 && 
           fscanf(y_file, "%lf %lf", &t_val, &y_val) == 2) {
        
        x_exacto = cos(t_val);
        y_exacto = -sin(t_val);
        
        double err_x = fabs(x_val - x_exacto);
        double err_y = fabs(y_val - y_exacto);
        
        if (err_x > error_x_max) error_x_max = err_x;
        if (err_y > error_y_max) error_y_max = err_y;
        
        puntos++;
    }
    
    fclose(x_file);
    fclose(y_file);
    
    printf("  Solución exacta:   x(t) = cos(t), y(t) = -sin(t)\n");
    printf("  Energía inicial:   E = x² + y² = %.6f\n", energia_inicial);
    printf("  Energía final:     E = x² + y² = %.6f\n", energia_final);
    printf("  Error en energía:  ΔE = %.2e\n", error_energia);
    printf("  Error máximo x(t): %.2e\n", error_x_max);
    printf("  Error máximo y(t): %.2e\n", error_y_max);
    printf("  Puntos calculados: %d\n", puntos);
    printf("  Valores finales:   x(%.1f) = %.6f, y(%.1f) = %.6f\n", 
           T_FINAL, x, T_FINAL, y);
    printf("  Valores exactos:   cos(%.1f) = %.6f, -sin(%.1f) = %.6f\n", 
           T_FINAL, cos(T_FINAL), T_FINAL, -sin(T_FINAL));
    
    // ============================================================================
    // INFORMACIÓN DE ARCHIVOS GENERADOS
    // ============================================================================
    printf("\nARCHIVOS GENERADOS:\n");
    printf("─────────────────────────────────────────────────────────────\n");
    printf("  sistema_fase.dat        → Plano de fase (x vs y)\n");
    printf("  sistema_x.dat           → x(t) vs t\n");
    printf("  sistema_y.dat           → y(t) vs t\n");
    printf("  sistema_temporal.gp     → Script para gráfico temporal\n");
    printf("  sistema_fase_plot.gp    → Script para plano de fase\n");
    printf("  %s   → Gráfico temporal\n", NOMBRE_GRAFICO1);
    printf("  %s         → Gráfico de fase\n", NOMBRE_GRAFICO2);
    
    printf("\n╔═══════════════════════════════════════════════════════════════╗\n");
    printf("║                       PROCESO COMPLETADO                      ║\n");
    printf("╚═══════════════════════════════════════════════════════════════╝\n");
    
    return 0;
}