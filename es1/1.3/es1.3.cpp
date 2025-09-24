#include <iostream>
#include <fstream>
#include <string>
#include "random.h"
#include <cmath>
#include <vector>

using namespace std;

// funzione per stimare l'incertezza statistica
double error (const vector<double>& AV, const vector<double>& AV2, int n) { 
   if (n==0){
       return 0;
   } else {
       return sqrt((AV2[n]- (AV[n] * AV[n]))/n);
    };
};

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

int M = 100000;  //numero di lanci
int N = 100;    //numero di blocchi
int Q = M/N;    //numero di elementi nel blocco
double d = 2;   //distanza tra le righe
double l = 1;   //lunghezza dell'ago

vector<double> block_av(N, 0.0);    //Vettore delle medie di blocco 
vector<double> block_av2(N, 0.0);   //Vettore delle medie di blocco al quadrato
vector<double> cu_av(N, 0.0);       //Vettore delle medie cumulative
vector<double> cu_av2(N, 0.0);      //Vettore delle medie al quadrato cumulative
vector<double> unc(N, 0.0);         //Vettore delle incertezze

//medie di blocco
for (int i=0; i<N; i++){            //ciclo sui blocchi
    int N_hit = 0;                  //contatore di eventi successful - ago tocca riga

    for(int j=0; j<Q; j++){         //ciclo sugli elementi del blocco
        //coordinate estremo 1
        double x0 = rnd.Rannyu();
        double y0 = rnd.Rannyu(0,d);
        
        //calcolo dell'angolo 
        double x;
        double y;

        do {                         //genero un punto all'interno della circonferenza di raggio 1, centrata in x0,y0
            x = rnd.Rannyu(x0-1, x0+1);
            y = rnd.Rannyu(y0-1,y0+1);
        } while (pow(x-x0,2)+pow(y-y0,2) > 1); 

        double sin_theta = (y-y0)/sqrt(pow(x-x0,2)+pow(y-y0,2));

        //condizione perchè tocchi la riga
        double y2 = y0 + l*sin_theta;
        if (y2 > d || y2 < 0){
            N_hit ++;
        }
    }

    double pi = (2*l*Q)/(d*N_hit);

    block_av[i] = pi;             
    block_av2[i] = pi * pi;
};

//medie cumulative
for (int i=0; i<N; i++){
   for (int j=0; j<=i; j++){
      cu_av[i] += block_av[j];      //riempio il vettore della media cumulativa con le somme delle medie per j<i (somme cumulative)
      cu_av2[i] += block_av2[j];    //riempio vettore dei quadrati delle medie con le somme dei quadrati delle medie
   };
   cu_av[i] /= (i+1);               //divido ogni valore delle somme cumulative per il numero di blocchi che sto sommando fin'ora
   cu_av2[i] /= (i+1);              //divido ogni valore delle somme quadrate cumulative per "        "        "
   unc[i] = error(cu_av, cu_av2, i);
};

ofstream outFile("OUTPUT/pigreco.txt");

if (!outFile) {
cerr << "Errore nell'apertura del file!" << endl;
return 1;
}

// Scrittura dei dati nel file
for (int i = 0; i < N; i++) {
    outFile << cu_av[i] << "\t" << unc[i] << endl;
};

outFile.close();

return 0;

}