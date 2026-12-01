gcc -o0 damage-loop.c -lm -o damage-loop.ce -g
# the manuscript currently uses 3 cases: BER (0,0); TR (5,0); intramolecular TR (6,0)
./damage-loop.ce 0 0 > out-0-0.txt &
./damage-loop.ce 5 0 > out-5-0.txt &
./damage-loop.ce 6 0 > out-6-0.txt &
