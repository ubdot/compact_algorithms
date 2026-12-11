#include "ucde_nc.h"
#include <stdio.h>

double ucde_nc(double *solution, double f, uint64_t cr_bin, int num_exe, int max_FE, double np, int dim, double (*feval)(double *, int)){
    double *mu_v, *std_v, *trial, *pop, *fpop;
    int i, j, l, k, m;
    uint64_t i_smp[4];
    int tot_gen_upop, tot_fe=0, elite;
    double ftrial;
    
    mu_v    = (double*)calloc(dim, sizeof(double));
    std_v   = (double*)calloc(dim, sizeof(double));
    trial   = (double*)calloc(dim, sizeof(double));
    fpop    = (double*)calloc(NPOP, sizeof(double));
    pop     = (double*)calloc((NPOP*dim), sizeof(double));

    elite       = 0;
    //initialize PV
    for(i=0; i<dim; i++){
        mu_v[i] = 0.0;
        std_v[i]= 10.0;
        sampleSolution(mu_v[i], std_v[i], pop, 5, i, dim);
    }
    //initialize pop
    for(i=0; i<NPOP; i++){
        fpop[i] = feval(&pop[i*dim], dim);
        tot_fe++;
        //Each sampled solution compete with elite
        if(i!=elite && fpop[i] < fpop[elite]){
            elite = i;
        }
    }

    while (tot_fe < max_FE){
        //micro population module
        for(l=0; l<num_exe; l++){
            for(i=0; i<NPOP; i++){
                //Bin crossover with the mutant vector
                i_smp[0]    = i;
                randSample(i_smp, NPOP, 3);
                j   = (int)(next() % (uint64_t)dim);
                for(k=0; k<dim; k++){
                    //create mutant element if needed only
                    if(next() < cr_bin || k==j){
                        trial[k]    = pop[i_smp[1]*dim + k] + f*(pop[i_smp[2]*dim + k] - pop[i_smp[3]*dim + k]);
                        //fix bounds
                        while(trial[k]>1.0f){
                            trial[k]-=2.0f;
                        }
                        while(trial[k]<-1.0f){
                            trial[k]+=2.0f;
                        }
                    }else{
                        trial[k]    = pop[i*dim + k];
                    }
                }
                
                //Competition and update of the model
                ftrial  = feval(trial, dim);
                tot_fe++;
                if(ftrial < fpop[i]){
                    //update model
                    updatePv(mu_v, std_v, trial, &pop[i*dim], np, dim);
                    for(k=0; k<dim; k++){
                        if(pop[i*dim+k]  != trial[k]){
                            pop[i*dim+k]  = trial[k];
                        }
                    }
                    fpop[i] = ftrial;
                    //update elite position
                    if(i != elite && fpop[i]<fpop[elite]){
                        elite = i;
                    }
                }else{
                    //update model
                    updatePv(mu_v, std_v, &pop[i*dim], trial, np, dim);
                }
                if(tot_fe >= max_FE){
                    break;
                }
            }
            if(tot_fe >= max_FE){
                break;
            }
        }

        //restart the worst elements in pop 
        if(tot_fe < max_FE){
            for(i=0; i<dim; i++){
                sampleSolution(mu_v[i], std_v[i], pop, elite, i, dim);
            }
            //elite=0;
            for(i=0; i<NPOP; i++){
                if(elite == i) {continue;}
                fpop[i] = feval(&pop[i*dim], dim);
                tot_fe++;
                if(i!=elite && fpop[i] < fpop[elite]){
                    elite = i;
                }
                if(tot_fe >= max_FE){
                    break;
                }
            }
        }
    }
    for(i=0; i<3; i++){
        if(i >= elite)
            i_smp[i]    = i+1;
        else
            i_smp[i]    = i;
    }
    
    ftrial  = fpop[elite];
    for(i=0; i<dim; i++){
        solution[i] = pop[elite*dim + i];
    }

    free(pop);
    free(fpop);
    free(mu_v);
    free(std_v);
    free(trial);
    pop     = NULL;
    mu_v    = NULL;
    std_v   = NULL;
    trial   = NULL;
    fpop    = NULL;
    return ftrial;
}


double parUcde_nc(double f, uint64_t cr_bin, int num_exe, int max_FE, double np, int dim, double (*feval)(double *, int, int), uint64_t *seed, int prob){
    double *mu_v, *std_v, *trial, *pop, *fpop;
    int i, j, l, k, m;
    uint64_t i_smp[4];
    int tot_gen_upop, tot_fe=0, elite;
    double ftrial;
    
    mu_v    = (double*)calloc(dim, sizeof(double));
    std_v   = (double*)calloc(dim, sizeof(double));
    trial   = (double*)calloc(dim, sizeof(double));
    fpop    = (double*)calloc(NPOP, sizeof(double));
    pop     = (double*)calloc((NPOP*dim), sizeof(double));

    elite       = 0;
    //initialize PV
    for(i=0; i<dim; i++){
        mu_v[i] = 0.0;
        std_v[i]= 10.0;
        parSampleSolution(mu_v[i], std_v[i], pop, 5, i, dim, seed);
    }
    //initialize pop
    for(i=0; i<NPOP; i++){
        fpop[i] = feval(&pop[i*dim], dim, prob);
        tot_fe++;
        //Each sampled solution compete with elite
        if(i!=elite && fpop[i] < fpop[elite]){
            elite = i;
        }
    }

    while (tot_fe < max_FE){
        //micro population module
        for(l=0; l<num_exe; l++){
            for(i=0; i<NPOP; i++){
                //Bin crossover with the mutant vector
                i_smp[0]    = i;
                parRandSample(i_smp, NPOP, 3, seed);
                j   = (int)(nextInput(seed) % (uint64_t)dim);
                for(k=0; k<dim; k++){
                    //create mutant element if needed only
                    if(nextInput(seed) < cr_bin || k==j){
                        trial[k]    = pop[i_smp[1]*dim + k] + f*(pop[i_smp[2]*dim + k] - pop[i_smp[3]*dim + k]);
                        //fix bounds
                        while(trial[k]>1.0f){
                            trial[k]-=2.0f;
                        }
                        while(trial[k]<-1.0f){
                            trial[k]+=2.0f;
                        }
                    }else{
                        trial[k]    = pop[i*dim + k];
                    }
                }
                
                //Competition and update of the model
                ftrial  = feval(trial, dim, prob);
                tot_fe++;
                if(ftrial < fpop[i]){
                    //update model
                    updatePvB(mu_v, std_v, trial, &pop[i*dim], np, dim);
                    for(k=0; k<dim; k++){
                        if(pop[i*dim+k]  != trial[k]){
                            pop[i*dim+k]  = trial[k];
                        }
                    }
                    fpop[i] = ftrial;
                    //update elite position
                    if(i != elite && fpop[i]<fpop[elite]){
                        elite = i;
                    }
                }else{
                    //update model
                    updatePvB(mu_v, std_v, &pop[i*dim], trial, np, dim);
                }
                if(tot_fe >= max_FE){
                    break;
                }
            }
            if(tot_fe >= max_FE){
                break;
            }
        }

        //restart the worst elements in pop 
        if(tot_fe < max_FE){
            for(i=0; i<dim; i++){
                parSampleSolution(mu_v[i], std_v[i], pop, elite, i, dim, seed);
            }
            //elite=0;
            for(i=0; i<NPOP; i++){
                if(elite == i) {continue;}
                fpop[i] = feval(&pop[i*dim], dim, prob);
                tot_fe++;
                if(i!=elite && fpop[i] < fpop[elite]){
                    elite = i;
                }
                if(tot_fe >= max_FE){
                    break;
                }
            }
        }
    }
    
    ftrial  = fpop[elite];

    free(pop);
    free(fpop);
    free(mu_v);
    free(std_v);
    free(trial);
    pop     = NULL;
    mu_v    = NULL;
    std_v   = NULL;
    trial   = NULL;
    fpop    = NULL;
    return ftrial;
}