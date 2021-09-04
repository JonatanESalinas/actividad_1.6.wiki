En este código, se solucionan cada una de las ecuaciones diferenciales de la actividad de forma numérica usando el método Runge-Kutta de orden 4, de forma **secuencial**.

Primero, se incluyen los encabezados necesarios. Se usará la librería math y Openmp. Además, se define el valor de la constante PI, y se define el número 'N', la cantidad de puntos en el intervalo de evaluación.
```c
#include<stdio.h>
#include <math.h>
#include "omp.h"

#define PI 3.14159265

static long mi_N = 50000;

```
Ahora bien, se declaran cada una de las funciones que corresponden a las ecuaciones diferenciales de la actividad, para luego aplicar el método de Runge-Kutta de orden 4:
```c
double function1(double ti, double wi){
    return ( (ti*exp(3*ti)) - (2*wi) );
}

double function2(double ti, double wi){
    return ( 1 + pow(ti-wi,2) );
}

double function3(double ti, double wi){
    return ( 1 + (wi/ti) );
}

double function4(double ti, double wi){
    return ( cos(2*ti*wi) + sin(3*ti*wi) );
}
```
Ahora, se declara la función `rungekuta`. Esta función aplicará el método Runge-Kutta de orden 4 para la ecuación que se le indique en su tercer parámetro. Además, recibe el valor de N y el nombre del archivo de resultados que va a generar.

La función comienza abriendo un nuevo archivo para escribir en él. Se declaran ciertas variables útiles como la condición inicial `w0=PI/4`, y el intervalo de evaluación `a=0,b=PI;`.
```c
void rungekuta(int valor_n, char * nombre_file, int que_ecuacion){
        
    FILE * fptr;
    
    long N = valor_n;
    fptr=fopen(nombre_file,"w");

    fprintf(fptr, "Datos que encuentra el metodo de Rungecuta(variable ind.\t variable dep.\t numero de thread)\n");
    double h,t,w;
    double w0=PI/4,a=0,b=PI;
    int i;
    w=w0;

    fprintf(fptr, "%f\t %f\n", a, w);
```
Ahora, se comienza con un ciclo `for `para aplicar el método numérico. Como se mencionó, el tercer parámetro de la función `rungekuta` indica la ecuación con la que se está trabajando. Dependiendo dicha ecuación, es la que se usará para aplicar el método. Finalmente, se escribe en el archivo el resultado de esa iteración. Esto sucede hasta que se llega al final del intervalo de evaluación. Por último, se cierra el archivo donde se escribieron los resultados.
```c
    for(i=0;i<N;i++){
        h=(b-a)/N;
        t=a+(h*i);

        if(que_ecuacion == 1){
            double k1 = h*(function1(t, w));
            double k2 = h*(function1(t + (h/2.0), w + (k1/2.0)) );
            double k3 = h*(function1(t + (h/2.0), w + (k2/2.0)) ); 
            double k4 = h*(function1(t + h, w + k3));
            w = w + (1.0/6.0)*(k1 + 2*k2 + 2*k3 + k4);
        }
        else if(que_ecuacion == 2){
            double k1 = h*(function2(t, w));
            double k2 = h*(function2(t + (h/2.0), w + (k1/2.0)) );
            double k3 = h*(function2(t + (h/2.0), w + (k2/2.0)) ); 
            double k4 = h*(function2(t + h, w + k3));
            w = w + (1.0/6.0)*(k1 + 2*k2 + 2*k3 + k4);
        }
        else if(que_ecuacion == 3){
            double k1 = h*(function3(t, w));
            double k2 = h*(function3(t + (h/2.0), w + (k1/2.0)) );
            double k3 = h*(function3(t + (h/2.0), w + (k2/2.0)) ); 
            double k4 = h*(function3(t + h, w + k3));
            w = w + (1.0/6.0)*(k1 + 2*k2 + 2*k3 + k4);
        }
        else if(que_ecuacion == 4){
            double k1 = h*(function4(t, w));
            double k2 = h*(function4(t + (h/2.0), w + (k1/2.0)) );
            double k3 = h*(function4(t + (h/2.0), w + (k2/2.0)) ); 
            double k4 = h*(function4(t + h, w + k3));
            w = w + (1.0/6.0)*(k1 + 2*k2 + 2*k3 + k4);
        }

        fprintf(fptr, "%f\t %f \t numero de thread:%d\n", t+h, w,omp_get_thread_num());
    }

    fclose(fptr);
}
```
La siguiente parte corresponde al ` main`. Se declaran los nombres de cada uno de los archivos que mostrarán los resultados del método numérico para cada ecuación. Luego, se guarda el tiempo de inicio y se ejecuta cuatro veces el método Runge-Kutta de orden 4, una vez para cada ecuación diferencial, de forma secuencial. Después, se guarda el tiempo de fin y se calcula el tiempo que tardó el programa.
```c
int main()
{
    char nombre1[15] = "Runge1_sec.txt";
    char nombre2[15] = "Runge2_sec.txt";
    char nombre3[15] = "Runge3_sec.txt";
    char nombre4[15] = "Runge4_sec.txt";   

    const double startTime = omp_get_wtime();

    rungekuta(mi_N, nombre1, 1);
    rungekuta(mi_N, nombre2, 2);
    rungekuta(mi_N, nombre3, 3);
    rungekuta(mi_N, nombre4, 4);

    const double endTime = omp_get_wtime();
    printf("tomo (%lf) segundos\n", (endTime -startTime));

}
```
Para este programa secuencial, el tiempo de ejecución fue de **0.501 seg**:
![screen_sec](https://user-images.githubusercontent.com/38736789/132075275-0bfd75cb-22d7-42ab-a618-9110a9ef7a4d.png)
![screen_paral](https://user-images.githubusercontent.com/38736789/132075299-df6740c0-95b6-4e74-9497-88b4ae90081d.png)
