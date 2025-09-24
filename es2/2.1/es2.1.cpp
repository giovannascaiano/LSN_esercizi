#include <iostream>
#include <fstream>
#include <string>
#include "random.h"
#include <cmath>
#include <vector>

using namespace std;

//funzione per valutare l'incertezza statistica
double error (const vector<double>& AV, const vector<double>& AV2, int n) {
   if (n==0){
      return 0;
   } else {
      return sqrt((AV2[n]- (AV[n] * AV[n]))/n);
   };
};

//pdf esercizio 2.1 - in random.cpp ho implementato il metodo per campionarla
double p (double x){
   return 2*(1-x);
}

//funzione esercizio 2.1 --> pi/2*cos...
double f (double x){
   return M_PI/2 *(cos(x*(M_PI/2)));
}

int main(){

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
    
   int M = 10000;      //numero lanci 
   int N = 100;         //numero blocchi
   int L = M / N;       //numero di lanci in ciascun blocco

   //DISTRIBUZIONE UNIFORME - METODO DELLA MEDIA 
    
   vector<double> block_av(N, 0.0);
   vector<double> block_av2(N, 0.0);
   vector<double> cu_av(N, 0.0);
   vector<double> cu_av2(N, 0.0);
   vector<double> unc(N, 0.0);
    
   for (int i=0; i<N; i++){                     //ciclo sui blocchi
      double sum_unif = 0;
    
      for(int j=0; j<L; j++){                   //ciclo sugli elementi del blocco
         sum_unif += f(rnd.Rannyu());
      };
    
      block_av[i] = sum_unif/L;                      //vettore delle medie dei blocchi
      block_av2[i] = block_av[i] * block_av[i]; //vettore dei quadrati delle medie dei blocchi  
   };
    
   for (int i=0; i<N; i++){
      for (int j=0; j<=i; j++){
         cu_av[i] += block_av[j];      //riempio il vettore della media cumulativa con le somme delle medie per j<i (somme cumulative)
         cu_av2[i] += block_av2[j];    //riempio vettore dei quadrati delle medie con le somme dei quadrati delle medie
      };
      cu_av[i] /= (i+1);               //divido ogni valore delle somme cumulative per il numero di blocchi che sto sommando fin'ora
      cu_av2[i] /= (i+1);              //divido ogni valore delle somme quadrate cumulative per "        "        "
      unc[i] = error(cu_av, cu_av2, i);
   };
    
   ofstream outFile("OUTPUT/uniform.txt");
    
   if (!outFile) {
      cerr << "Errore nell'apertura del file!" << endl;
      return 1;
   };
    
   // Scrittura dei dati nel file
   for (int i = 0; i < N; i++) {
      outFile << cu_av[i] << "\t" << unc[i] << endl;
   };
    
   outFile.close();

   //azzero i vettori per riutilizzarli 
   for (int i = 0; i < N; i++){
      block_av[i] = 0;
      block_av2[i] = 0;
      cu_av[i] = 0;
      cu_av2[i] = 0;
      unc[i] = 0;
   }

   //IMPORTANCE SAMPLING
    
   for (int i=0; i<N; i++){                     //ciclo sui blocchi
      double sum_IS = 0;
    
      for(int j=0; j<L; j++){                   //ciclo sugli elementi del blocco
         double x = rnd.pdf_es2();
         sum_IS += f(x)/p(x);
      };
    
      block_av[i] = sum_IS/L;                      //vettore delle medie dei blocchi
      block_av2[i] = block_av[i] * block_av[i];    //vettore dei quadrati delle medie dei blocchi  
   };
    
   for (int i=0; i<N; i++){
      for (int j=0; j<=i; j++){
         cu_av[i] += block_av[j];      //riempio il vettore della media cumulativa con le somme delle medie per j<i (somme cumulative)
         cu_av2[i] += block_av2[j];    //riempio vettore dei quadrati delle medie con le somme dei quadrati delle medie
      };
      cu_av[i] /= (i+1);               //divido ogni valore delle somme cumulative per il numero di blocchi che sto sommando fin'ora
      cu_av2[i] /= (i+1);              //divido ogni valore delle somme quadrate cumulative per "        "        "
      unc[i] = error(cu_av, cu_av2, i);
   };
    
   ofstream outFile2("OUTPUT/importance_sampling.txt");
    
   if (!outFile) {
      cerr << "Errore nell'apertura del file!" << endl;
      return 1;
   };
    
   // Scrittura dei dati nel file
   for (int i = 0; i < N; i++) {
      outFile2 << cu_av[i] << "\t" << unc[i] << endl;
   };
    
   outFile2.close();

    
   return 0;
}