//THABANG DHLAMINI (MINI-PROJECT: GLAUBER ALGORITHMN) Reference: Used DeepSeek to break down the Correlation formula for me
#include <stdio.h> 
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

int main(int argc, char *argv[]){

    int n = atoi(argv[1]);   //number of sweeps, should match those in the main Glauber code
    char *mag_file = argv[2]; //magnetization data
    char *En_file = argv[3];  //energy data

    double *M = (double*)malloc(n * sizeof(double));
    double *E = (double*)malloc(n * sizeof(double));

    FILE *fp_m = fopen(mag_file, "r");
    FILE *fp_e = fopen(En_file, "r");

    int sweep;

    for (int i = 0; i < n; i++){
        fscanf(fp_m, "%d %lf",&sweep, &M[i]);
    }
    fclose(fp_m);

    for (int i = 0; i < n; i++){
        fscanf(fp_e, "%d %lf",&sweep, &E[i]);
    }
    fclose(fp_e);

    double total_m = 0.0;
    double total_e = 0.0;
    double total_m2 = 0.0;
    double total_e2 = 0.0;

    for (int i = 0; i < n; i++){ //Computing sums for averages
        total_m += M[i];   
        total_e += E[i];   
        total_m2 += M[i] * M[i];
        total_e2 += E[i] * E[i];
    }
    double avg_m = total_m / n;
    double avg_m2 = total_m2 / n;
    double avg_E = total_e / n;
    double avg_E2 = total_e2 / n;

    FILE *out_m = fopen("AC_M.txt", "w");
    FILE *out_e = fopen("AC_E.txt", "w");

    for (int tau = 0; tau < n/2; tau++){
        double sumC_m = 0.0;
        double sumC_e = 0.0;
        int count = 0;
        
        for (int t = 0; t < n - tau; t++){
            sumC_m += (M[t]-avg_m) * (M[t + tau] - avg_m); //Covariance
            sumC_e += (E[t]-avg_E) * (E[t + tau] - avg_E);
            count++;
        }

        double numerator_m = sumC_m / count;
        double numerator_e = sumC_e / count;
        double denominator_m = avg_m2 - (avg_m * avg_m); //Variance for normalisation
        double denominator_e = avg_E2 - (avg_E * avg_E);

        double Ctau_m = numerator_m / denominator_m; //Autocorrelations
        double Ctau_e = numerator_e / denominator_e;

        fprintf(out_m, "%d %.4f\n", tau, Ctau_m);
        fprintf(out_e, "%d %.4f\n", tau, Ctau_e);
    }

    fclose(out_m);
    fclose(out_e);
    free(M);
    free(E);
    return EXIT_SUCCESS;
}