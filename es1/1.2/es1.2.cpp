#include <iostream>
#include <fstream>
#include <string>
#include "random.h"
#include <cmath>
#include <vector>

using namespace std;

int main(){

//Inizializzo il generatore di numeri casuali
Random rnd;
int seed[4];
int p1, p2;
ifstream Primes("Primes");
if (Primes.is_open()){
    Primes >> p1 >> p2 ;
} else cerr << "PROBLEM: Unable to open Primes" << endl;
Primes.close();
 
ifstream input("seed.in");
string property;
if (input.is_open()){
    while ( !input.eof() ){
        input >> property;
        if( property == "RANDOMSEED" ){
            input >> seed[0] >> seed[1] >> seed[2] >> seed[3];
            rnd.SetRandom(seed,p1,p2);
        }
    }
    input.close();
} else cerr << "PROBLEM: Unable to open seed.in" << endl;

vector<int> N{1, 2, 10, 100};
int nstep = 10000;

double dice;
double exp;
double cauchy;

//ciclo sugli N (esegue per N=1,2,10,100)
for (int i = 0; i < 4; i++){   
    
    ofstream outFile("OUTPUT/n_"+ to_string(N[i])+".txt");
    if (!outFile) {
    cerr << "Errore nell'apertura del file!" << endl;
    return 1;
    }

    for (int j = 0; j < nstep; j++){

        dice = 0;
        exp = 0;
        cauchy = 0;

        for (int k = 0; k < N[i]; k++){
            dice += rnd.Rannyu();
            exp += rnd.Exp(1);
            cauchy += rnd.CauchyLorentz(1, 0);
        }
        
        double mean_dice = dice/N[i];
        double mean_exp = exp/N[i];
        double mean_cauchy = cauchy/N[i];

        outFile << mean_dice << "\t" << mean_exp << "\t" << mean_cauchy << endl;
    }
outFile.close();

}

return 0;
}