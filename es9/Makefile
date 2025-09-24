CC = g++
CFLAGS = -O3 --std=c++14
AFLAGS = -larmadillo
all: es9
es9 : population.o cromosoma.o random.o PointsGenerator.o es9.o 
	$(CC) population.o cromosoma.o random.o PointsGenerator.o es9.o -o es9 $(AFLAGS)
es9.o : es9.cpp population.h cromosoma.h PointsGenerator.h
	$(CC) -c es9.cpp -o es9.o $(CFLAGS)
population.o : population.cpp population.h random.h cromosoma.h
	$(CC) -c population.cpp -o population.o $(CFLAGS)
cromosoma.o : cromosoma.cpp cromosoma.h
	$(CC) -c cromosoma.cpp -o cromosoma.o $(CFLAGS)
random.o : random.cpp random.h
	$(CC) -c random.cpp -o random.o $(CFLAGS)
pointsGenerator.o: pointsGenerator.cpp pointsGenerator.h
	$(CC) -c pointsGenerator.cpp -o pointsGenerator.o $(CFLAGS)
clean :
	rm *.o es9

