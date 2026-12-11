//THABANG DHLAMINI (MINI-PROJECT: GLAUBER ALGORITHMN)
#include <stdio.h>    //(INTIAL CONDITIONS: RANDOM SPIN CONFIGURATION)
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

int main(int argc, char *argv[]){
        int L = atoi(argv[1]);   //Argument for the lattice size for computation (100 and 200)
        double sweeps = atoi(argv[2]); //number of sweeps for each lattice size 
        double ratios [] = {0.3,0.35,0.4,0.45,0.5,0.55,0.6}; //Temperatures considered for this experiment expressed as J/kT
        int num_ratios = sizeof(ratios) / sizeof(ratios[0]);

        srand(time(NULL));

        //FILE *fp_mag = fopen("Magnetization_Sweeps.txt", "w");
        //fprintf(fp_mag, "sweep, m\n");

        //FILE *fp_En = fopen("Energy_Sweeps.txt", "w");
        //fprintf(fp_En, "sweep, E\n");

        /*FILE *fp_binder = fopen("BC.txt", "w");
        fprintf(fp_binder, "tmp, b\n");*/

        FILE *fp_ms = fopen("MS.txt", "w");
        fprintf(fp_ms,"tmp, ms\n");

        FILE *fp_HC = fopen("HC.txt", "w");
        fprintf(fp_HC, "tmp, HC\n");

        int **lattice = (int**)malloc(L * sizeof(int*)); //Memory allocatition
        for (int i = 0; i < L; i++){
            lattice[i] = (int*)malloc(L * sizeof(int));
        }

        int equil_sweeps = sweeps / 2;
        int measure_sweeps = sweeps - equil_sweeps;

        for (int r = 0; r < num_ratios; r++){
            double beta = ratios[r];

            for (int i = 0; i < L; i++){
                for (int j = 0; j < L; j++){
                    if (rand() % 2 == 0){
                        lattice[i][j] = 1;
                    }
                    else{
                        lattice[i][j] = -1;
                    }
                    //printf("%2d", lattice[i][j]);
                }
                //printf("\n");
            }
            double total_m = 0.0;
            double total_m2 = 0.0;
            double total_m4 = 0.0;
            double total_E = 0.0;
            double total_E2 = 0.0;

            int above = 0;
            int below = 0;
            int right = 0;
            int left = 0;

            //Implementing the boundary conditions (Periodic Boundary Conditions)
            for (int s = 0; s < equil_sweeps; s++){
                for (int i = 0; i < L; i++){
                    for (int j = 0; j < L; j++){
                        int rnd_spin = lattice[i][j];
                        
                        if (i == 0){
                            above = lattice[L - 1][j];
                        }
                        else{
                            above = lattice[i -1][j];
                        }
                        if (i == L - 1){
                            below = lattice[0][j];
                        }
                        else{
                            below = lattice[i + 1][j];
                        }
                        if (j == 0){
                            left = lattice[i][L - 1];
                        }
                        else{
                            left = lattice[i][j - 1];
                        }
                        if (j == L - 1){
                            right = lattice[i][0];
                        }
                        else{
                            right = lattice[i][j + 1];
                        }
                       
                        int dH = 2 * rnd_spin * (above + left + below + right); //Change in energy of the ssytem

                        double Z = (double)rand() / (RAND_MAX + 1.0);
                        double P  = 1.0 / (1.0 + exp(beta * dH));
                        if (Z < P){
                            lattice[i][j] = -rnd_spin;
                        }
                    }
                }
            }

            for (int s = 0; s < measure_sweeps; s++){
                for (int i = 0; i < L; i++){
                    for (int j = 0; j < L; j++){
                        int rnd_spin = lattice[i][j];
                        
                        if (i == 0){
                            above = lattice[L - 1][j];
                        }
                        else{
                            above = lattice[i -1][j];
                        }
                        if (i == L - 1){
                            below = lattice[0][j];
                        }
                        else{
                            below = lattice[i + 1][j];
                        }
                        if (j == 0){
                            left = lattice[i][L - 1];
                        }
                        else{
                            left = lattice[i][j - 1];
                        }
                        if (j == L - 1){
                            right = lattice[i][0];
                        }
                        else{
                            right = lattice[i][j + 1];
                        }
                       
                        int dH = 2 * rnd_spin * (above + left + below + right); //Change in energy of the ssytem

                        double Z = (double)rand() / (RAND_MAX + 1.0);
                        double P  = 1.0 / (1.0 + exp(beta * dH));
                        if (Z < P){
                            lattice[i][j] = -rnd_spin;
                        }
                    }
                }
                double m = 0.0;
                for (int i = 0; i < L; i++){
                    for (int j = 0; j < L; j++){
                        m += lattice[i][j];
                    }
                }
                //m /= L * L;
                total_m += m;
                total_m2 += m * m;
                total_m4 += m * m * m * m;

                //fprintf(fp_mag,"%d %.5f\n", s, m);

                double E = 0.0;
                for (int i = 0; i < L; i++){
                    for (int j = 0; j < L; j++){
                        int rnd_spin = lattice[i][j];

                        if (i == L - 1){
                            below = lattice[0][j];
                        }
                        else{
                            below = lattice[i + 1][j];
                        }
                        if (j == L - 1){
                            right = lattice[i][0];
                        }
                        else{
                            right = lattice[i][j + 1];
                        }

                        E += rnd_spin * (below + right);
                    }
                }
                //E /= L * L;
                total_E += E;
                total_E2 += E * E;

                //fprintf(fp_En, "%d %.4f\n", s, E);
            }
                
            //Final state of the system
            for (int i = 0; i < L; i++){
                for (int j = 0; j < L; j++){
                    //printf("%2d ", lattice[i][j]);
                }
                //printf("\n");
            }
            //computing averages
            double N = (double) L * (double) L;
            double m_avg = total_m / measure_sweeps;
            double m2_avg = total_m2 / measure_sweeps;
            double m4_avg = total_m4 / measure_sweeps;
            double E_avg = total_E / measure_sweeps;
            double E2_avg = total_E2 / measure_sweeps;

            double T = 1 / beta;
            double ms = (m2_avg - m_avg * m_avg) / (T);
            double Cv = (E2_avg - E_avg * E_avg)  / (T * T);
            double BC = 1.0 - (m4_avg / (3.0 * m2_avg * m2_avg));

            //fprintf(fp_binder, "%.3f, %.3f\n", beta, BC);
            fprintf(fp_HC, "%.3f, %.3f\n", beta, Cv);
            fprintf(fp_ms, "%.3f, %.3f\n", beta, ms);
        }
  
    //freeing up the memory
    for (int i = 0; i < L; i++){
        free(lattice[i]);
    }
    free(lattice);  
    //fclose(fp_binder);  
    fclose(fp_HC);
    fclose(fp_ms);

    return EXIT_SUCCESS;
}