#include <iostream>
#include <cmath>
#include <armadillo>
#include <fstream>
#include "random.h"

using namespace std;
using namespace arma;

//funzione che genera n punti sulla circonferenza di raggio r
mat randomCircle (int n, double r){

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

    mat points(n,2);    //matrice di double di armadillo

    for (int i = 0; i<n; i++){
        double theta = rnd.Rannyu()*2*M_PI;
        points(i,0) = r*cos(theta);
        points (i,1) = r*sin(theta);
    }

    return points;
}

//funzione che genera n punti dentro al quadrato di lato l
mat randomSquare(int n, double l){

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

    mat points(n,2);

    for (int i = 0; i<n; i++){
        points(i,0) = l*(rnd.Rannyu() - 0.5);
        points(i,1) = l*(rnd.Rannyu() - 0.5);
    }

    return points;    
}

//funzione che legge i punti da un file
mat ReadPoints(const string& filename){
    mat points;

    ifstream inFile(filename);
    if (!inFile) {
        cerr << "Errore apertura file cap_prov_ita.dat" << endl;
    return mat();
    }

    // conta quante righe ci sono nel file
    int n_cities = 0;
    double x, y;
    while (inFile >> x >> y) {
        n_cities++;
    }
    inFile.close();

    // ridimensiona la matrice punti
    points.set_size(n_cities, 2);

    // rileggi il file e riempi la matrice
    inFile.open(filename);
    int i = 0;
    while (inFile >> x >> y) {
        points(i,0) = x;
        points(i,1) = y;
        i++;
    }
    inFile.close();
return points;
}

//funzione che stampa i punti su un file
void printPoints(mat points){

    ofstream outFile("OUTPUT/points.txt");

    if (!outFile) {
        cerr << "Errore nell'apertura del file!" << endl;
        return;
    }


    for (int i = 0; i < points.n_rows; i++) {
            outFile << points(i,0) << "\t" << points (i,1) << endl;
    }

outFile.close();

}


//funzione che calcola la distanza di ogni punto da ogni punto 
mat calculateDistance (mat points){

    int n = points.n_rows;
    mat distance (n,n);

    for (int i = 0; i < n; i++){
        for (int j= 0; j < n; j++){
            distance (i, j) = sqrt(pow(points(i,0) - points(j,0), 2) + pow(points(i,1) - points(j,1), 2));
        }
    } 

    return distance;
}

//funzione che stampa la matrice delle distanze su file
void printDistance(mat distance){

    ofstream outFile("OUTPUT/distance_matrix.txt");

    if (!outFile) {
        cerr << "Errore nell'apertura del file!" << endl;
        return;
    }


    for (int i = 0; i < distance.n_rows; i++) {
        for (int j = 0; j < distance.n_rows; j++){
            outFile << distance(i,j) << "\t";
        }
        outFile << endl;
    }

outFile.close();
}

