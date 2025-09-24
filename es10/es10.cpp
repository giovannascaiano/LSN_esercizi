#include "cromosoma.h"
#include "population.h"
#include "PointsGenerator.h"
#include <mpi.h>

using namespace std;
using namespace arma;

int main(int argc, char *argv[]){

//inizializzo il processo in parallelo 
MPI_Init(&argc, &argv);
int size, rank;
//setto size e rank
MPI_Comm_size(MPI_COMM_WORLD, &size); 
MPI_Comm_rank(MPI_COMM_WORLD, &rank); 

mat punti = ReadPoints("INPUT/cap_prov_ita.dat"); 
mat distanze = calculateDistance(punti);
//printDistance(distanze);

int n_cities = punti.n_rows;
int n_cromo = 1000;
int n_generations = 2000;
int n_migr = 200;
ofstream outFile("OUTPUT/MIGRATION/loss_and_averages_rank" + to_string(rank) + ".txt");
    if (!outFile) {
        cerr << "Errore nell'apertura del file!" << endl;
        return 0;
    }

//algoritmo genetico

population pop;
pop.initialize_pop_parallel(rank, n_cities, n_cromo);

for (int i = 0; i<n_generations; i++){
    pop.mutation();
    pop.sort(distanze);
    pop.evolution();
    pop.sort(distanze);
    if (i % n_migr == 0 && i != 0) {    //fa la migrazione ogni n_migr volte
            MPI_Barrier(MPI_COMM_WORLD);//sincronizza tutti i processi prima della migrazione
            pop.migration(rank, size);
            pop.sort(distanze);
    }
    outFile << pop.getCromosoma(0).getloss(distanze) << "\t" << pop.Ave_BestHalf(distanze) << endl;
}

    outFile.close();

//stampo su file il percorso finale ottenuto
pop.printPath(punti, "OUTPUT/MIGRATION/Best_Path_rank" + to_string(rank) + ".txt");
//pop.getCromosoma(0).printloss(distanze);

double best_loss = pop.getCromosoma(0).getloss(distanze);
cout << "Best loss rank" << rank << "= " << best_loss << endl;

MPI_Finalize();
return 0;

}

