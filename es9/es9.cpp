#include "cromosoma.h"
#include "population.h"
#include "PointsGenerator.h"

using namespace std;
using namespace arma;

int main(){

int n_cities = 34;
int n_generations = 500;
ofstream outFile("OUTPUT/loss_and_averages.txt");
    if (!outFile) {
        cerr << "Errore nell'apertura del file!" << endl;
        return 0;
    }

//genera i punti e determina le distanze
mat punti = randomSquare(n_cities, 1);
mat distanze = calculateDistance(punti);
printPoints(punti);
printDistance(distanze);

//algoritmo genetico
population pop;
pop.initialize_pop();

for (int i = 0; i<n_generations; i++){
    pop.mutation();
    pop.sort(distanze);
    pop.evolution();
    pop.sort(distanze);
    outFile << pop.getCromosoma(0).getloss(distanze) << "\t" << pop.Ave_BestHalf(distanze) << endl;
}

    outFile.close();

//stampo su file il percorso finale ottenuto
pop.printPath(punti);
//pop.getCromosoma(0).printloss(distanze);

double best_loss = pop.getCromosoma(0).getloss(distanze);
cout << "Best loss: " << best_loss << endl;

return 0;

}