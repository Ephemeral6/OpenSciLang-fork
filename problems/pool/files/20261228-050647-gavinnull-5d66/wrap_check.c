/* C semantics check: wrap happens only when the sum is stored in uint8_t.
   gcc -O2 -Wall wrap_check.c -o wrap_check && ./wrap_check */
#include <stdint.h>
#include <stdio.h>

int main(void) {
    long wrong_store = 0, wrong_promoted = 0, wrong_ctrl = 0;
    const int32_t I = 3;
    for (int a = 0; a < 256; a++)
        for (int b = 0; b < 256; b++) {
            uint8_t ra = (uint8_t)a, rb = (uint8_t)b;
            int32_t v_true = I * (a + b);
            uint8_t s8 = ra + rb;                 /* narrow store: wraps mod 256 */
            int32_t v_narrow = I * (int32_t)s8;   /* then widen */
            int32_t v_prom = I * (ra + rb);       /* integer promotion: no wrap */
            int32_t v_ctrl = I * ((int32_t)ra + (int32_t)rb);
            if (v_narrow != v_true) {
                wrong_store++;
                if (v_true - v_narrow != 256 * I) { printf("unexpected loss\n"); return 1; }
            }
            if (v_prom != v_true) wrong_promoted++;
            if (v_ctrl != v_true) wrong_ctrl++;
        }
    printf("I=%d narrow_store_wrong=%ld promoted_expr_wrong=%ld widen_first_wrong=%ld\n",
           I, wrong_store, wrong_promoted, wrong_ctrl);
    volatile uint8_t ra_mid = 128;
    uint8_t s = (uint8_t)(ra_mid + ra_mid);
    printf("128+128 stored in uint8_t = %u, V(I=3) = %d (true 768)\n", s, I * s);
    return 0;
}
