CC = mpic++
CFLAGS = -O3 --std=c++14
AFLAGS = -larmadillo
all: es10
es10 : population.o cromosoma.o random.o PointsGenerator.o es10.o 
	$(CC) population.o cromosoma.o random.o PointsGenerator.o es10.o -o es10 $(AFLAGS)
es10.o : es10.cpp population.h cromosoma.h PointsGenerator.h
	$(CC) -c es10.cpp -o es10.o $(CFLAGS)
population.o : population.cpp population.h random.h cromosoma.h
	$(CC) -c population.cpp -o population.o $(CFLAGS)
cromosoma.o : cromosoma.cpp cromosoma.h
	$(CC) -c cromosoma.cpp -o cromosoma.o $(CFLAGS)
random.o : random.cpp random.h
	$(CC) -c random.cpp -o random.o $(CFLAGS)
PointsGenerator.o: PointsGenerator.cpp PointsGenerator.h
	$(CC) -c PointsGenerator.cpp -o PointsGenerator.o $(CFLAGS)
clean :
	rm *.o es10

