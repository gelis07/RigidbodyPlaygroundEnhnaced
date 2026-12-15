#include <stdio.h>


using v16f = float __attribute__((vector_size(64), aligned(64)));
using v16i = int __attribute__((vector_size(64)));
int main()
{
    v16f a = {1, 2, 3, 4,  5,  6, 7,  8,  9, 10, 11, 12, 13, 14, 15 ,16};
    v16f b = {2, 1, 2, 8, 10, 12, 6, 16, 18, 20,  9, 24,  3, 28, 30, 32};
    v16i mask = (v16i)(b < a);

    v16f t = (v16f)((v16i)b & mask);

    for(int i = 0; i < 16; i++)
        printf("%f\n", t[i]);
}