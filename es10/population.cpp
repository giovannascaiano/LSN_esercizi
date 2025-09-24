#include "cromosoma.h"
#include "population.h"
#include "random.h"
#include <armadillo>
#include <cmath>
#include <mpi.h>
#include <algorithm>


void population :: getPop() const {
   for (int i = 0; i < _n_cromo; i++) {
      cout << "Cromosoma " << i << ": " << endl << _cromosoma(i).getCromo() << endl;
   }
}

const cromosoma& population :: getCromosoma(int i) const { 
   return _cromosoma(i);
}

void population :: printPath(mat& points, const string& filepath){

   ofstream outFile(filepath);

   if (!outFile) {
      cerr << "Errore nell'apertura del file!" << endl;
      return;
   }

   int cities = _cromosoma(0).getNcities();

   for (int i = 0; i < cities; i++) {
      int j = _cromosoma(0).getCromo()[i];
      outFile << j << "\t" << points(j,0) << "\t" << points(j,1) << endl;
   }

outFile.close();

}

double population :: Ave_BestHalf(mat distanze){

   double sum = 0;
   for (int i = 0; i < _n_cromo/2; i++){
      sum += _cromosoma(i).getloss(distanze);
   }
   double ave = sum/(_n_cromo/2);

return ave;

}

void population :: initialize_pop(int ncities, int ncromo) {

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
            _rnd.SetRandom(seed,p1,p2);
         }
      }
      input.close();
   } else cerr << "PROBLEM: Unable to open seed.in" << endl;

   _n_cromo = ncromo;
   _cromosoma.set_size(_n_cromo);

   for (int i = 0; i < _n_cromo; i++) {
      _cromosoma(i).initialize_cromo(ncities);
      _cromosoma(i).permutazione(_rnd);

      if (!_cromosoma(i).check()) {
         cout << "Vincoli non rispettati nell'inizializzazione della popolazione" << endl;
      }
   }
}

void population :: initialize_pop_parallel(int rank, int ncities, int ncromo){

   int seed[4];
   int p1, p2;
   ifstream Primes("Primes");
   if (Primes.is_open()){
      for (int i=0; i<rank; i++)    //differenzio i rank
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
            _rnd.SetRandom(seed,p1,p2);
         }
      }
      input.close();
   } else cerr << "PROBLEM: Unable to open seed.in" << endl;

   _n_cromo = ncromo;
   _cromosoma.set_size(_n_cromo);
   for (int i = 0; i < _n_cromo; i++) {
      _cromosoma(i).initialize_cromo(ncities);
      _cromosoma(i).permutazione(_rnd);

      if (!_cromosoma(i).check()) {
         cout << "Vincoli non rispettati nell'inizializzazione della popolazione" << endl;
      }
   }
}

/* void population :: sort(const mat& distanze){
   for (int i=0; i<_n_cromo-1; i++){
      for (int j=0; j<_n_cromo-1-i; j++){
         double loss1 = _cromosoma(j).getloss(distanze);
         double loss2 = _cromosoma(j+1).getloss(distanze);
         if (loss1>loss2) {
            cromosoma tmp = _cromosoma(j);
            _cromosoma(j) = _cromosoma (j+1);
            _cromosoma(j+1) = tmp;
         }
      }
   }
} */

//algoritmo di sort più veloce
void population::sort(const mat& distanze) {
    std::vector<cromosoma> tmp(_n_cromo);  // crea vector di dimensione _n_cromo

    // copia manualmente dal field al vector
    for (int i = 0; i < _n_cromo; ++i)
        tmp[i] = _cromosoma(i);

    // std::sort sul vector
    std::sort(tmp.begin(), tmp.end(),
        [&distanze](const cromosoma &a, const cromosoma &b) {
            return a.getloss(distanze) < b.getloss(distanze);
        });

    // copia indietro nel field
    for (int i = 0; i < _n_cromo; ++i)
        _cromosoma(i) = tmp[i];
}


int population :: selection() {
   int j = static_cast<int>(_n_cromo*pow(_rnd.Rannyu(),2));
   return j;
}

field<cromosoma> population::crossover(const cromosoma& genitore1, const cromosoma& genitore2) {

   field<cromosoma> figli(2);
   cromosoma figlio1, figlio2;

   figlio1.initialize_cromo(genitore1.getNcities());
   figlio2.initialize_cromo(genitore1.getNcities());

   int cut = static_cast<int>(_rnd.Rannyu() * (genitore1.getNcities() - 1)) + 1;

    //lascio uguale la prima parte del singolo cromosoma fino al cut
   for (int i = 0; i < cut; ++i) {
      figlio1.getCromo()[i] = genitore1.getCromo()[i];
      figlio2.getCromo()[i] = genitore2.getCromo()[i];
   }

    //metto nel cromosoma i geni dell'altro mantenendo l'ordine e escludendo i duplicati
   int idx1 = cut;
   for (int i = 0; i < genitore2.getNcities(); ++i) {
      int city = genitore2.getCromo()[i];
      if (!any(figlio1.getCromo().head(cut) == city)) {
            figlio1.getCromo()[idx1] = city;
            ++idx1;
      }
   }

    //faccio la stessa cosa per l'altro figlio
   int idx2 = cut;
   for (int i = 0; i < genitore1.getNcities(); ++i) {
      int city = genitore1.getCromo()[i];
      if (!any(figlio2.getCromo().head(cut) == city)) {
            figlio2.getCromo()[idx2] = city;
            ++idx2;
      }
   }

   figli(0) = figlio1;
   figli(1) = figlio2;

   if (!figlio1.check() || !figlio2.check()) {
    cout << "Vincoli non rispettati dopo crossover!" << endl;
   }
   return figli;
}

void population :: evolution() {

   field <cromosoma> newgen;
   newgen.set_size(_n_cromo);

   for (int k = 0; k < _n_cromo; k++){

      double prob = _rnd.Rannyu();

      if (prob > 0.9 || k == _n_cromo - 1){

         newgen(k) = _cromosoma(selection());

      } else {             //crossover con probabilità 90%

         cromosoma genitore1 = _cromosoma(selection());
         cromosoma genitore2 = _cromosoma(selection());

         field <cromosoma> figli = crossover (genitore1, genitore2);

         newgen(k) = figli(0);      //setto il primo figlio

         if (k + 1 < _n_cromo) {    //inserisco il secondo figlio sempre tranne se ho finito i k, e faccio andare avanti di due 
            newgen(k + 1) = figli(1);
            ++k;
         }
      }
   }

   _cromosoma = newgen;

}

void population :: mutation (){

   for (int i = 0; i <_n_cromo; i++){

      double prob = _rnd.Rannyu();

      //faccio una mutazione con probabilità 10%
      if (prob<0.1){
         int mut = static_cast<int>(_rnd.Rannyu()*4) + 1;               //seleziona il tipo di mutazione da eseguire
         int sel = static_cast<int>(_rnd.Rannyu()*_n_cromo);            //seleziona il cromosoma da mutare

         if (mut == 1){

            _cromosoma(sel).randomSwap(_rnd);

         } else if (mut == 2){

            _cromosoma(sel).shift(_rnd);

         } else if (mut == 3){

            _cromosoma(sel).blockSwap(_rnd);

         } else if (mut == 4){

            _cromosoma(sel).inversion(_rnd);

         }
      }  
   }
}


void population::migration(int rank, int size) {
   int n_cities = _cromosoma(0).getNcities();

   //prendo il best "locale"
   uvec best_cromo = _cromosoma(0).getCromo();

   //converto in array C per MPI
   std::vector<int> best_path(n_cities);
   for (int i = 0; i < n_cities; i++) {
      best_path[i] = static_cast<int>(best_cromo[i]);
   }

   //allocare spazio per raccogliere i best di tutti i rank
   std::vector<int> all_bests(size * n_cities);

   //raccolgo i best di tutti con MPI_Allgather
   MPI_Allgather(
      best_path.data(), n_cities, MPI_INT,   // invio del mio best
      all_bests.data(), n_cities, MPI_INT,   // ricezione di tutti i best
      MPI_COMM_WORLD
   );

   //Scelgo un rank casuale diverso dal mio
   int index;
   do {
      index = static_cast<int>(_rnd.Rannyu()*size);
   } while (index == rank);

   //ricostruisco il cromosoma ricevuto
    uvec received_cromo(n_cities);
    for (int i = 0; i < n_cities; i++) {
      received_cromo[i] = all_bests[index * n_cities + i];
   }

   //inserisco il best ricevuto al posto del peggior individuo
   _cromosoma(_n_cromo - 1).setCromo(received_cromo);

}

//funzione migrazione che però era deterministica
/* void population :: migration(int rank, int size){

   int n_cities = _cromosoma(0).getNcities();
   uvec send_cromo = _cromosoma(0).getCromo(); //cromosoma da inviare
   uvec rec_cromo(n_cities);                  //cromosoma da ricevere

   int to = (rank + 1) % size;                //rank al quale invio
   int from = (rank - 1 + size) % size;       //rank dal quale ricevo

   //Inizializza MPI_Request
   MPI_Request rec_request, send_request;

   //Ricezione non bloccante (il rank dice "voglio ricevere")
   MPI_Irecv(rec_cromo.memptr(), n_cities, MPI_UNSIGNED_LONG, from, 0, MPI_COMM_WORLD, &rec_request);

   //Invio non bloccante del cromosoma migliore (il rank dice "voglio inviare")
   MPI_Isend(send_cromo.memptr(), n_cities, MPI_UNSIGNED_LONG, to, 0, MPI_COMM_WORLD, &send_request);

   //Attende il completamento della ricezione (che identifica tramite request)
   MPI_Wait(&rec_request, MPI_STATUS_IGNORE);

   // Inserisce il cromosoma ricevuto nel peggior individuo
   _cromosoma(_n_cromo - 1).setCromo(rec_cromo);

   //Attende il completamento dell'invio
   MPI_Wait(&send_request, MPI_STATUS_IGNORE);

}
 */