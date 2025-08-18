# armath

`armath` is a lightweight C math library for **real-time control** on embedded systems (e.g., STM32).  
It provides fast, deterministic implementations of trigonometric functions, Clarke/Park transforms, and vector utilities commonly used in motor control and signal processing.

---

## Features

- Fast **Clarke & Park transforms** and their inverses  
- Space Vector Modulation (SVM) helpers  
- Optimized **sin/cos** and `atan2` using lookup tables  
- Complex number and vector math utilities  
- Deterministic execution, with optional RAM/CCMRAM placement support on STM32  

---

## Getting Started

### 1. Add sources

Copy `armath.c` and `armath.h` into your project.

### 2. Initialize once

```c
#include "armath.h"

int main(void) {
    armath_init(); // initialize trig lookup tables

    float c, s;
    cost_sint(1.0f, &c, &s);  // example: cos/sin from LUT
}
```
### 3. Build

- **Embedded (STM32 / ARM)**  
  Add `armath.c` and `armath.h` to your CubeIDE / Keil project.  

- **Desktop (for testing)**  
  ```bash
  gcc -O3 -std=c11 -o test test.c armath.c -lm

## Example Usage

// Clarke transform
vec_abc iabc = {.a = 1.0f, .b = -0.5f, .c = -0.5f};
vec_xy iab;
abc2xy(iabc, &iab);

// Park transform
vec_xy idq;
xy2dq(iab, &idq, theta_elec);

## License

This project is licensed under the MIT License - see the [LICENSE](./LICENSE) file for details.
