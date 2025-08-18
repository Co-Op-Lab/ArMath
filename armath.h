#include "math.h"

#if defined(__STM32F0xx_HAL_H) || defined(__STM32F1xx_HAL_H) || defined(__STM32F2xx_HAL_H) || \
    defined(__STM32F3xx_HAL_H) || defined(__STM32F4xx_HAL_H) || defined(__STM32F7xx_HAL_H) || \
    defined(__STM32L0xx_HAL_H) || defined(__STM32L1xx_HAL_H) || defined(__STM32L4xx_HAL_H) || \
    defined(STM32G0xx_HAL_H) || defined(STM32G4xx_HAL_H) || defined(STM32H7xx_HAL_H) || \
    defined(STM32WBxx_HAL_H) || defined(STM32WLxx_HAL_H)
 //#define CCMRAM __attribute__((section(".ccmram")))
#define RAM __attribute__((section(".RAM")))
#define RAM_FUN __attribute__((section(".RamFunc")))
//#define RAM_FUN __attribute__((long_call))// overriding ram execution because it is not advantageous
#else
#include <stdint.h>
#define RAM 
#define RAM_FUN 
#endif

typedef struct {
	float a;// phase A
	float b;// phase B
	float c;// phase C
}vec_abc;

typedef struct {
	float x;// direct
	float y;// quadrature
}vec_xy;

typedef struct {
	float r;// radius
	float t;// angle
}vec_pol;

void vec3add(vec_abc vin1, vec_abc vin2, vec_abc* vout);
void vec2add(vec_xy vin1, vec_xy vin2, vec_xy* vout);
void vec3sub(vec_abc vin1, vec_abc vin2, vec_abc* vout);
void vec2sub(vec_xy vin1, vec_xy vin2, vec_xy* vout);
float vec3dot(vec_abc vin1, vec_abc vin2);
float vec2dot(vec_xy vin1, vec_xy vin2);
void xy2svm(vec_xy vin, vec_abc* vout);
void pol2svm(vec_pol vin, vec_abc* vout);
float atan2t(float yin, float xin);
void cost_sint(float arg, float* cout, float* sout);
void abc2xy(vec_abc vin, vec_xy* vout);
void xy2abc(vec_xy vin, vec_abc* vout);
void dq2xy(vec_xy vin, vec_xy* vout, float angle);
void xy2dq(vec_xy vin, vec_xy* vout, float angle);
void abc2dq(vec_abc vin, vec_xy* vout, float angle);
void dq2abc(vec_xy vin, vec_abc* vout, float angle);
void pol2xy(vec_pol vin, vec_xy* vout);
void xy2pol(vec_xy vin, vec_pol* vout);
float absf(float arg);
int32_t floor_(float arg);
int32_t ceil_(float arg);
int32_t round_(float arg);
float wrap2pi(float arg);
float wrap2pifst(float arg);
float signf(float input);
float stepf(float input);
float max(float input, float max);
float min(float input, float min);
float sat(float input, float max, float min);
void armath_init(void);
int cos_init(void);
int atan_init(void);
void cosf_sinf(float arg, float* cout, float* sout);
float sinf_(float arg);
float cosf_(float arg);
