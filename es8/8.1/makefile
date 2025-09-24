CC = g++
CFLAGS = -Wall -O3 --std=c++11

es8.1 : es8.1.o random.o metropolis.o
	$(CC) es8.1.o random.o metropolis.o -o es8.1

es8.1.o : es8.1.cpp metropolis.h random.h
	$(CC) -c es8.1.cpp -o es8.1.o $(CFLAGS)

random.o : random.cpp random.h
	$(CC) -c random.cpp -o random.o $(CFLAGS)

metropolis.o : metropolis.cpp metropolis.h point.h random.h
	$(CC) -c metropolis.cpp -o metropolis.o $(CFLAGS)

clean :
	rm -f *.o es8.1 seed.out
