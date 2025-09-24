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
  
int M = 100000;
int N = 100;
int L = M / N;

//CALCOLO DELLA MEDIA <r>

vector<double> block_av(N, 0.0);    //Vettore delle medie di blocco 
vector<double> block_av2(N, 0.0);   //Vettore delle medie di blocco al quadrato
vector<double> cu_av(N, 0.0);       //Vettore delle medie cumulative
vector<double> cu_av2(N, 0.0);      //Vettore delle medie al quadrato cumulative
vector<double> unc(N, 0.0);         //Vettore delle incertezze

//medie di blocco
for (int i=0; i<N; i++){            //ciclo sui blocchi
   double sum = 0;

   for(int j=0; j<L; j++){         //ciclo sugli elementi del blocco
      sum += rnd.Rannyu();
   };

   block_av[i] = sum/L;             
   block_av2[i] = block_av[i] * block_av[i];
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

ofstream outFile_media("OUTPUT/output_media.txt");

if (!outFile_media) {
    cerr << "Errore nell'apertura del file!" << endl;
    return 1;
};

// Scrittura dei dati nel file
for (int i = 0; i < N; i++) {
    outFile_media << cu_av[i] << "\t" << unc[i] << endl;
};

outFile_media.close();


//CALCOLO DELLA VARIANZA
vector<double> sigma_block_av(N, 0.0);    //Vettore delle medie di blocco 
vector<double> sigma_block_av2(N, 0.0);   //Vettore delle medie di blocco al quadrato
vector<double> sigma_cu_av(N, 0.0);       //Vettore delle medie cumulative
vector<double> sigma_cu_av2(N, 0.0);      //Vettore delle medie al quadrato cumulative
vector<double> sigma_unc(N, 0.0);         //Vettore delle incertezze

//medie di blocco
for (int i=0; i<N; i++){                  //ciclo sui blocchi
   double sum = 0;

   for(int j=0; j<L; j++){                //ciclo sugli elementi del blocco
      sum += pow((rnd.Rannyu()-0.5),2);
   };

   sigma_block_av[i] = sum/L;             
   sigma_block_av2[i] = sigma_block_av[i] * sigma_block_av[i];
};

//medie cumulative
for (int i=0; i<N; i++){
   for (int j=0; j<=i; j++){
      sigma_cu_av[i] += sigma_block_av[j];      //riempio il vettore della media cumulativa con le somme delle medie per j<i (somme cumulative)
      sigma_cu_av2[i] += sigma_block_av2[j];    //riempio vettore dei quadrati delle medie con le somme dei quadrati delle medie
   };
   sigma_cu_av[i] /= (i+1);                     //divido ogni valore delle somme cumulative per il numero di blocchi che sto sommando fin'ora
   sigma_cu_av2[i] /= (i+1);                    //divido ogni valore delle somme quadrate cumulative per "        "        "
   sigma_unc[i] = error(sigma_cu_av, sigma_cu_av2, i);
};

ofstream outFile_varianza("OUTPUT/output_varianza.txt");

if (!outFile_varianza) {
    cerr << "Errore nell'apertura del file!" << endl;
    return 1;
};

// Scrittura dei dati nel file
for (int i = 0; i < N; i++) {
    outFile_varianza << sigma_cu_av[i] << "\t" << sigma_unc[i] << endl;
};

outFile_varianza.close();

//test chi quadro 
int m = 100;                           //numero di intervalli
int n = 10000;                         //numero lanci
int l = n/m; 
vector<double> chi (m, 0.0);           //vettore di valori di chi quadro per ogni intervallo

for (int i=0; i<m; i++){               //ciclo sull'intervallo
   vector <double> count (m, 0.0);     //vettore dei conteggi
   for (int j=0; j<n; j++){            //genero n numeri casuali
      double r = rnd.Rannyu();
      int k = static_cast<int>(r*m);
      count[k] += 1;                   //aumento di 1 il bin corrispondente
   }
   for (int j=0; j<m; j++){
      chi[i] += pow(count[j]-l,2)/l;   //calcolo chi quadro per ogni intervallo
   }
}

ofstream outFile_chiquadro("OUTPUT/output_chiquadro.txt");

if (!outFile_chiquadro) {
    cerr << "Errore nell'apertura del file!" << endl;
    return 1;
}

// Scrittura dei dati nel file
for (int i = 0; i < m; i++) {
    outFile_chiquadro << chi[i] << endl;
}

outFile_chiquadro.close();

return 0;
}