#include <stdio.h>    //THABANG DHLAMINI 26082772 (RANDOM SPINS)
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

int main(int argc, char *argv[]){
    clock_t start, end;
    double cpu_time_used;
    start = clock();
    int L = atoi(argv[1]);
    double ratios [] = {0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60};
    int sweeps = atoi(argv[2]);
    double k = 1.0;
    double J = 1.0; 
    double critical_T = 0.44;
    int num_ratios = sizeof(ratios) / sizeof(ratios[0]);
    //double T = J / (k * ratios)
 
    srand(time(NULL));

    FILE *fp_sweeps = fopen("Magnetisation.txt", "w"); //writes results in txt files
    fprintf(fp_sweeps, "sweeps, m\n");

    FILE *fp_temp = fopen("Sweeps.txt", "w");
    fprintf(fp_temp, "tmp, m\n");

    FILE *fp_ms = fopen("magnetic_sus.txt", "w");
    fprintf(fp_ms, "beta, ms\n");

    FILE *fp_Cv = fopen("Specific_heat.txt", "w");
    fprintf(fp_Cv, "beta, Cv\n");

    FILE *fp_EF = fopen("Energy_fluctuations.txt", "w");
    fprintf(fp_EF, "beta, EF\n");

    FILE *fp_MF = fopen("Magnetic_fluctuations.txt", "w");
    fprintf(fp_MF, "beta, MF\n");

    FILE *fp_mt = fopen("magnetic_susceptibility_2.txt","w");
    fprintf(fp_mt, "t, ms\n");

    FILE *fp_ct = fopen("specific_heat_2.txt", "w");
    fprintf(fp_ct,"t, ct\n");

    FILE *fp_conf = fopen("Configuration.txt", "w");

    int **lattice = (int**)malloc(L * sizeof(int*)); //Memory allocation for the array of arrays (Lattice)
    for (int i = 0; i < L; i++){
        lattice[i] = (int*)malloc(L * sizeof(int));
    } 

    for (int r = 0; r < num_ratios; r++){ //This is so to loop over the rations array. Do the below calculations for each temp in ratios
        double beta = ratios[r];

        for (int i = 0; i < L; i++){ //Placing random spins randomly on the sites of the lattice
            for (int j = 0; j < L; j++){
                if (rand() % 2 == 0){
                    lattice[i][j] = 1; //Randomly placing spin up on the lattice
                }
                else{
                    lattice[i][j] = -1; //Randomly placing spin down on the lattice
                }
            }
        }

        double total_m = 0.0;   //Initialization
        double total_m2 = 0.0;
        double total_E = 0.0;
        double total_E2 = 0.0;
    
        int equil_sweeps = sweeps / 2;
        int measure_sweeps = sweeps - equil_sweeps; 

        for (int s = 0 ; s < equil_sweeps; s++){
            for (int i = 0; i < L; i++){
                for (int j = 0; j < L; j++){
                    int spin_r = lattice[i][j];
                    int above = lattice[(i - 1 + L) % L][j];   //calculating the neighbours of spin at the chosen site
                    int left = lattice[i][(j - 1 + L) % L];
                    int below = lattice[(i + 1) % L][j];
                    int right = lattice[i][(j + 1) % L];

                    int dH = 2 * spin_r * (above + left + below + right); //Hamiltonian without the external magnetic field
                    //int dH = (2 * spin_r * (above + left + below + right)) - h * (lattice[i][j]); //Hamiltonian with the presence of external magnetic field

                    double Z = (double)rand() / (RAND_MAX + 1.0);
                    double BF = exp(-dH * beta);
 
                    if (dH <= 0 || Z < BF){
                        lattice[i][j] = -spin_r;
                    }
                }
            }
        }

        for (int s = 0; s < measure_sweeps; s++){
            for (int i = 0; i < L; i++){
                for (int j = 0; j < L; j++){
                    int spin_r = lattice[i][j];
                    int above = lattice[(i - 1 + L) % L][j];   //calculating the neighbours of spin at the chosen site
                    int left = lattice[i][(j - 1 + L) % L];
                    int below = lattice[(i + 1) % L][j];
                    int right = lattice[i][(j + 1) % L];

                    int dH = 2 * spin_r * (above + left + below + right);

                    double Z = (double)rand() / (RAND_MAX + 1.0);
                    double BF = exp(-dH * beta);

                    if (dH <= 0 || Z < BF){
                        lattice[i][j] = -spin_r;
                    }
                }
            }
            
            double m = 0.0; //Calculating the magnetization after the sweep
            for (int i = 0; i < L; i++){
                for (int j = 0; j < L; j++){
                    m += lattice[i][j];
                }
            }
            m /= (L * L); //magnetization per spin
            total_m += m;
            total_m2 += m * m;

            //printf("%f\n", m * m);

            double E = 0.0; //Calculating the total internal energy
            for (int i = 0; i < L; i++){
                for (int j = 0; j < L; j++){
                    int s_spin = lattice[i][j];
                    int right = lattice[i][(j + 1) % L];
                    int below = lattice[(i + 1) % L][j];
                    E += - J * s_spin * (right + below);
                } 
            }
            //double EPS = E / (L * L); Energy per spin
            total_E += E;
            total_E2 += E * E;

            fprintf(fp_sweeps, "%d, %.3f\n", s + equil_sweeps, m);
            //printf("s = %d: m = %.3f\n", s + equil_sweeps, m);
        }

        //Printing the lattice for visualization (NB: RUN FOR ONE TEMPERATURE AT A TIME)
        for (int i = 0; i < L; i++){
            for (int j = 0; j < L; j++){
                //printf("%2d ", lattice[i][j]);
                fprintf(fp_conf, "%d ", lattice[i][j]);
            }
            //printf("\n");
            fprintf(fp_conf, "\n");
        }
        //Calculating the average magnetization and average energy
        double m_avg = total_m / measure_sweeps;
        double m2_avg = total_m2 / measure_sweeps;
        double E_avg = total_E / measure_sweeps;
        double E2_avg = total_E2 / measure_sweeps;
        
        double T = J / (k * beta);
        double t = critical_T / beta - 1; //defning small t to plot for magnetic susceptibility and specific heat
        double ms = (m2_avg - m_avg*m_avg) / (k * T); //magnetic susceptability
        double Cv = (E2_avg - E_avg*E_avg) / (k * T * T); //Specific heat
        double ms2 = (critical_T / (t + 1))*(m2_avg - m_avg*m_avg); //magnetic siceptibility as function of small t
        double Cv2 = (critical_T*critical_T / (t + 1)*(t + 1)) * (k / J) * (E2_avg - E_avg*E_avg);

        //Relative magnitude of fluctuations
        double EF = (E2_avg - E_avg*E_avg) / (E_avg*E_avg);
        double MF = (m2_avg - m_avg*m_avg) / (m_avg*m_avg);

        fprintf(fp_temp, "%.3f, %.3f\n", beta, m_avg);
        fprintf(fp_ms, "%.3f, %.3e\n", beta, ms);
        fprintf(fp_Cv, "%.3f, %.3e\n", beta, Cv);
        fprintf(fp_EF, "%.3f, %.3e\n", beta, EF);
        fprintf(fp_MF, "%.3f, %.3e\n", beta, MF);
        fprintf(fp_mt, "%.3f, %.3e\n", t, ms2);
        fprintf(fp_ct,"%.3f, %.3e\n", t, Cv2);
        //printf("%f\n", m2_avg); //Printed, needed for correlation function

    }
    
     //freeing up the memory
    for (int i = 0; i < L; i++){
        free(lattice[i]);
    }
    free(lattice);

    fclose(fp_sweeps);
    fclose(fp_temp); 
    fclose(fp_ms);
    fclose(fp_Cv);
    fclose(fp_EF);
    fclose(fp_MF);
    fclose(fp_conf);
    fclose(fp_ct);
    fclose(fp_mt);

    
    end = clock();
    cpu_time_used = ((double) (end - start)) / CLOCKS_PER_SEC;

    printf("time = %f\n", cpu_time_used);

    return EXIT_SUCCESS;
}