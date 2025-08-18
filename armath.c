#include "armath.h"

#define _pi 	3.1415926535897932384626433832795f
#define _2pi 	6.283185307179586476925286766559f
#define _1opi 	0.31830988618379067153776752674503f
#define _1o2pi 	0.15915494309189533576888376337251f
#define _2opi 	0.63661977236758134307553505349006f
#define _pio2 	1.5707963267948966192313216916398f
#define _pio3 	1.0471975511965977461542144610932f
#define _pio6 	0.52359877559829887307710723054658f
#define _2pio3 	2.0943951023931954923084289221863f
#define _3pio2 	4.7123889803846898576939650749193f
#define _3opi	0.95492965855137201461330258023509f
#define _sqr3 	1.7320508075688772935274463415059f
#define _sqr3o2 0.86602540378443864676372317075294f
#define _sqr3o3 0.57735026918962576450914878050196f
#define _sqr3o4 0.43301270189221932338186158537647f
#define _2osqr3 1.1547005383792515290182975610039f
#define _1o2 	0.5f
#define _1o3 	0.33333333333333333333333333333333f
#define _1o4 	0.25f
#define _3o4 	0.75f
#define _3o2	1.5f
#define _2o3 	0.66666666666666666666666666666667f
#define _1me	0.99999999999999999999999999999999f

// size of lookup-tables stored in RAM in 4 bytes units
// as they are all single precision floating points
// sizes must be a power of 2
// it is possible to store these variables in CCMRAM
// by using this prefix attribute : CCMRAM
// for example : CCMRAM float my_var;
// these tables need to be initialized after startup
// note that some functions require two tables

#define COS_SIZE 1024	// one table, bytes=size*4
#define ATAN_SIZE 1024	// two table, bytes=size*8

float RAM cos_tab[COS_SIZE + 1];		// cos(x) from 0 to pi/2
float RAM atan_tab[ATAN_SIZE + 1];		// atan(x) from 0 to 1
float RAM datan_tab[ATAN_SIZE + 1];	// 1/(x^2+1) from 0 to 1

uint32_t RAM cos_bit, cos_qmask, cos_mask;
uint32_t RAM atan_bit, atan_mask;

float RAM dx_cos, inv_dx_cos;
float RAM dx_atan, inv_dx_atan;


RAM_FUN void cpy3(vec_abc vin, vec_abc* vout)
{
	vout->a = vin.a;
	vout->b = vin.b;
	vout->c = vin.c;
}

RAM_FUN void cpy2(vec_xy vin, vec_xy* vout)
{
	vout->x = vin.x;
	vout->y = vin.y;
}

RAM_FUN void smul3(vec_abc vin, float sin, vec_abc* vout)
{
	vout->a = vin.a * sin;
	vout->b = vin.b * sin;
	vout->c = vin.c * sin;
}

RAM_FUN void smul2(vec_xy vin, float sin, vec_xy* vout)
{
	vout->x = vin.x * sin;
	vout->y = vin.y * sin;
}

RAM_FUN void emul3(vec_abc vin1, vec_abc vin2, vec_abc* vout)
{
	vout->a = vin1.a * vin2.a;
	vout->b = vin1.b * vin2.b;
	vout->c = vin1.c * vin2.c;
}

RAM_FUN void emul2(vec_xy vin1, vec_xy vin2, vec_xy* vout)
{
	vout->x = vin1.x * vin2.x;
	vout->y = vin1.y * vin2.y;
}

RAM_FUN void add3(vec_abc vin1, vec_abc vin2, vec_abc* vout)
{
	vout->a = vin1.a + vin2.a;
	vout->b = vin1.b + vin2.b;
	vout->c = vin1.c + vin2.c;
}

RAM_FUN void add2(vec_xy vin1, vec_xy vin2, vec_xy* vout)
{
	vout->x = vin1.x + vin2.x;
	vout->y = vin1.y + vin2.y;
}

RAM_FUN void sub3(vec_abc vin1, vec_abc vin2, vec_abc* vout)
{
	vout->a = vin1.a - vin2.a;
	vout->b = vin1.b - vin2.b;
	vout->c = vin1.c - vin2.c;
}

RAM_FUN void sub2(vec_xy vin1, vec_xy vin2, vec_xy* vout)
{
	vout->x = vin1.x - vin2.x;
	vout->y = vin1.y - vin2.y;
}

RAM_FUN float dot3(vec_abc vin1, vec_abc vin2)
{
	return  vin1.a * vin2.a + vin1.b * vin2.b + vin1.c * vin2.c;
}

RAM_FUN float dot2(vec_xy vin1, vec_xy vin2)
{
	return  vin1.x * vin2.x + vin1.y * vin2.y;
}

RAM_FUN void mul_cplx(vec_xy vin1, vec_xy vin2, vec_xy* vout)
{
	vout->x = vin1.x * vin2.x - vin1.y * vin2.y;
	vout->y = vin1.x * vin2.y + vin1.y * vin2.x;
}

RAM_FUN void div_cplx(vec_xy vin1, vec_xy vin2, vec_xy* vout)
{
	float inv_norm_vin2 = 1.0f / (vin2.x * vin2.x + vin2.y * vin2.y);
	vout->x = (vin1.x * vin2.x + vin1.y * vin2.y) * inv_norm_vin2;
	vout->y = (vin1.y * vin2.x - vin1.x * vin2.y) * inv_norm_vin2;
}

RAM_FUN float sigmoid(float input)
{
	return input / sqrtf(input * input + 1.0f);
}

RAM_FUN float norm2(vec_xy vin)
{
	return sqrtf(vin.x * vin.x + vin.y * vin.y);
}

RAM_FUN float angle(vec_xy vin)
{
	return atan2t(vin.y, vin.x);
}

RAM_FUN void xy2svm(vec_xy vin, vec_abc* vout)
{
	float sq3x = vin.x * _sqr3;
	float term1, term2, term3;
	int sec = (vin.y > sq3x) + ((vin.y < -sq3x) << 1) + ((vin.y < 0.0f) << 2);
	switch (sec) {
	case 0: //sector_1
		term1 = vin.x * _sqr3o2;
		term2 = vin.y * _3o2;
		term3 = vin.y * _1o2;
		vout->a = term3 + term1;
		vout->b = term2 - term1;
		vout->c = -term3 - term1;
		break;
	case 1: //sector_2
		term1 = vin.x * _sqr3;
		term2 = vin.y;
		term3 = -vin.y;
		vout->a = term1;
		vout->b = term2;
		vout->c = term3;
		break;
	case 3: //sector_3
		term1 = vin.x * _sqr3o2;
		term2 = vin.y * _3o2;
		term3 = vin.y * _1o2;
		vout->a = -term3 + term1;
		vout->b = term3 - term1;
		vout->c = -term2 - term1;
		break;
	case 7: //sector_4
		term1 = vin.x * _sqr3o2;
		term2 = vin.y * _3o2;
		term3 = vin.y * _1o2;
		vout->a = term3 + term1;
		vout->b = term2 - term1;
		vout->c = -term3 - term1;
		break;
	case 6: //sector_5
		term1 = vin.x * _sqr3;
		term2 = vin.y;
		term3 = -vin.y;
		vout->a = term1;
		vout->b = term2;
		vout->c = term3;
		break;
	case 4: //sector_6
		term1 = vin.x * _sqr3o2;
		term2 = vin.y * _3o2;
		term3 = vin.y * _1o2;
		vout->a = -term3 + term1;
		vout->b = term3 - term1;
		vout->c = -term2 - term1;
		break;
	}
}

RAM_FUN void pol2svm(vec_pol vin, vec_abc* vout)
{
	float co, so;
	//	cost_sint(vin.t+_pio3, &co, &so);
	int sec = ((int)(vin.t * _3opi)) - (vin.t < 0.0f);
	switch (sec) {
	case 0: //sector_1
		cost_sint(vin.t + _pio3, &co, &so);
		co *= vin.r;
		so *= vin.r;
		vout->a = so;
		vout->b = co * -_sqr3;
		vout->c = -so;
		break;
	case 1: //sector_2
		cost_sint(vin.t, &co, &so);
		co *= vin.r;
		so *= vin.r;
		vout->a = co * _sqr3;
		vout->b = so;
		vout->c = -so;
		break;
	case 2: //sector_3
		cost_sint(vin.t + _pio6, &co, &so);
		co *= vin.r;
		so *= vin.r;
		vout->a = co;
		vout->b = -co;
		vout->c = so * -_sqr3;
		break;
	case -3: //sector_4
		cost_sint(vin.t + _pio3, &co, &so);
		co *= vin.r;
		so *= vin.r;
		vout->a = so;
		vout->b = co * -_sqr3;
		vout->c = -so;
		break;
	case -2: //sector_5
		cost_sint(vin.t, &co, &so);
		co *= vin.r;
		so *= vin.r;
		vout->a = co * _sqr3;
		vout->b = so;
		vout->c = -so;
		break;
	case -1: //sector_6
		cost_sint(vin.t + _pio6, &co, &so);
		co *= vin.r;
		so *= vin.r;
		vout->a = co;
		vout->b = -co;
		vout->c = so * -_sqr3;
		break;
	}
}

RAM_FUN float atan2t(float yin, float xin)
{
	float arg, args;
	int index;
	if ((xin == 0.0f) && (yin == 0.0f)) return 0.0f;
	if (yin < xin) {
		if (yin > -xin) {
			if (yin > 0.0f) {
				arg = yin / xin;
				index = (((int)(arg * inv_dx_atan + _1o2)));
				arg -= index * dx_atan;
				return atan_tab[index] + datan_tab[index] * arg;
				//octave=0
			}
			else {
				arg = -yin / xin;
				index = (((int)(arg * inv_dx_atan + _1o2)));
				arg -= index * dx_atan;
				return -atan_tab[index] - datan_tab[index] * arg;
				//octave=7
			}
		}
		else {
			if (xin > 0.0f) {
				arg = -xin / yin;
				index = (((int)(arg * inv_dx_atan + _1o2)));
				arg -= index * dx_atan;
				return -_pio2 + atan_tab[index] + datan_tab[index] * arg;
				//octave=6
			}
			else {
				arg = xin / yin;
				index = (((int)(arg * inv_dx_atan + _1o2)));
				arg -= index * dx_atan;
				return -_pio2 - atan_tab[index] - datan_tab[index] * arg;
				//octave=5
			}
		}
	}
	else {
		if (yin > -xin) {
			if (xin > 0.0f) {
				arg = xin / yin;
				index = (((int)(arg * inv_dx_atan + _1o2)));
				arg -= index * dx_atan;
				return _pio2 - atan_tab[index] - datan_tab[index] * arg;
				//octave=1
			}
			else {
				arg = -xin / yin;
				index = (((int)(arg * inv_dx_atan + _1o2)));
				arg -= index * dx_atan;
				return _pio2 + atan_tab[index] + datan_tab[index] * arg;
				//octave=2
			}
		}
		else {
			if (yin > 0.0f) {
				arg = -yin / xin;
				index = (((int)(arg * inv_dx_atan + _1o2)));
				arg -= index * dx_atan;
				return _pi - atan_tab[index] - datan_tab[index] * arg;
				//octave=3
			}
			else {
				arg = yin / xin;
				index = (((int)(arg * inv_dx_atan + _1o2)));
				arg -= index * dx_atan;
				return -_pi + atan_tab[index] + datan_tab[index] * arg;
				//octave=4
			}
		}
	}
}

RAM_FUN void cost_sint(float arg, float* cout, float* sout)
{
	float co=0.0f, so= 0.0f;
	float args = arg * inv_dx_cos + _1o2;
	int integer = ((int)args) - (args < 0.0f);
	arg -= ((float)(integer)*dx_cos);
	int index1 = integer & cos_mask;
	int index2 = COS_SIZE - index1;
	int quadrant = (integer & cos_qmask) >> cos_bit;
	switch (quadrant) {
	case 0:
		co = cos_tab[index1];
		so = cos_tab[index2];//0
		break;
	case 1:
		co = -cos_tab[index2];
		so = cos_tab[index1];//1
		break;
	case 2:
		co = -cos_tab[index1];
		so = -cos_tab[index2];//2
		break;
	case 3:
		co = cos_tab[index2];
		so = -cos_tab[index1];//3
		break;
	}
	*cout = co - so * arg;
	*sout = so + co * arg;
}

RAM_FUN void abc2xy(vec_abc vin, vec_xy* vout)
{
	vout->x = (vin.a * 2.0f - vin.b - vin.c) * _1o3;
	vout->y = (vin.b - vin.c) * _sqr3o3;
}

RAM_FUN void xy2abc(vec_xy vin, vec_abc* vout)
{
	float term1 = -vin.x * _1o2;
	float term2 = vin.y * _sqr3o2;
	vout->a = vin.x;
	vout->b = term1 + term2;
	vout->c = term1 - term2;
}

RAM_FUN void dq2xy(vec_xy vin, vec_xy* vout, float angle)
{
	float co, so;
	cost_sint(angle, &co, &so);
	vout->x = co * vin.x - so * vin.y;
	vout->y = so * vin.x + co * vin.y;
}

RAM_FUN void xy2dq(vec_xy vin, vec_xy* vout, float angle)
{
	float co, so;
	cost_sint(angle, &co, &so);
	vout->x = co * vin.x + so * vin.y;
	vout->y = -so * vin.x + co * vin.y;
}

RAM_FUN void abc2dq(vec_abc vin, vec_xy* vout, float angle)
{
	float co, so;
	cost_sint(angle, &co, &so);
	float xt = (vin.a * 2.0f - vin.b - vin.c) * _1o3;
	float yt = (vin.b - vin.c) * _sqr3o3;
	vout->x = co * xt + so * yt;
	vout->y = -so * xt + co * yt;
}

RAM_FUN void dq2abc(vec_xy vin, vec_abc* vout, float angle)
{
	float co, so;
	cost_sint(angle, &co, &so);
	float xt = co * vin.x - so * vin.y;
	float yt = so * vin.x + co * vin.y;
	float term1 = -xt * 0.5f;
	float term2 = yt * _sqr3o2;
	vout->a = xt;
	vout->b = term1 + term2;
	vout->c = term1 - term2;
}

RAM_FUN void pol2xy(vec_pol vin, vec_xy* vout)
{
	float co, so;
	cost_sint(vin.t, &co, &so);
	vout->x = co * vin.r;
	vout->y = so * vin.r;
}

RAM_FUN void xy2pol(vec_xy vin, vec_pol* vout)
{
	vout->r = sqrtf(vin.x * vin.x + vin.y * vin.y);
	vout->t = atan2t(vin.y, vin.x);
}

RAM_FUN float absf(float arg)
{
	if (arg >= 0.0f) {
		return arg;
	}
	else {
		return -arg;
	}
}

RAM_FUN int32_t floor_(float arg)
{
	return (((int32_t)(arg)) - (arg < 0.0f));
}

RAM_FUN int32_t ceil_(float arg)
{
	return (((int32_t)(arg)) + (arg > 0.0f));
}

RAM_FUN int32_t round_(float arg)
{
	return (((int32_t)(arg + _1o2)) - (arg < -_1o2));
}

RAM_FUN float wrap2pi(float arg)
{
	return arg - ((float)(((int)(arg * _1o2pi + _1o2)) - (arg < -_pi))) * _2pi;
}

RAM_FUN float wrap2pifst(float arg)
{
	return arg + ((arg < -_pi) - (arg > _pi)) * _2pi;
}

RAM_FUN float signf(float input)
{
	return ((input) > 0.0f) - ((input) < 0.0f);
}

RAM_FUN float stepf(float input)
{
	return ((input) > 0.0f);
}

RAM_FUN float max(float input, float max)
{
	return (((input) < (max)) ? (max) : (input));
}

RAM_FUN float min(float input, float min)
{
	return (((input) > (min)) ? (min) : (input));
}

RAM_FUN float sat(float input, float max, float min)
{
	return (((input) > (max)) ? (max) : (((input) < (min)) ? (min) : (input)));
}

RAM_FUN int cos_init(void)
{
	float arg;
	dx_cos = 1.5707963267948966192313216916398f / COS_SIZE;
	inv_dx_cos = 1.0f / dx_cos;
	for (int i = 0; i < 32; i++) {
		if ((COS_SIZE >> i) & 1) {
			if ((COS_SIZE >> i) != 1) {
				return 0;
			}
			if (i == 32) return 0;
			cos_bit = i;
			break;
		}
	}
	cos_qmask = COS_SIZE + (COS_SIZE << 1);
	cos_mask = COS_SIZE - 1;
	for (int i = 0; i < COS_SIZE + 1; i++) {
		arg = ((float)i) * dx_cos;
		cos_tab[i] = cosf(arg);
	}
	return 1;
}

RAM_FUN int atan_init(void)
{
	float arg;
	dx_atan = 1.0f / ATAN_SIZE;
	inv_dx_atan = 1.0f / dx_atan;
	for (int i = 0; i < 32; i++) {
		if ((ATAN_SIZE >> i) & 1) {
			if ((ATAN_SIZE >> i) != 1) {
				return 0;
			}
			if (i == 32)return 0;
			atan_bit = i;
			break;
		}
	}
	atan_mask = ATAN_SIZE - 1;
	for (int i = 0; i < ATAN_SIZE + 1; i++) {
		arg = ((float)i) * dx_atan;
		atan_tab[i] = atanf(arg);
		datan_tab[i] = 1.0f / (arg * arg + 1.0f);
	}
	return 1;
}

RAM_FUN void cosf_sinf(float arg, float* cout, float* sout)
{
	float args = (arg + _pio2) * _1opi;
	int half_prd = ((int)args) - (args < 0.0f);
	arg -= ((float)(half_prd)*_pi);
	float co = 1.0f;
	float mul = arg;//x1
	float so = mul;
	mul *= arg;//x2
	co -= mul * 0.5f;
	mul *= arg;//x3
	so -= mul * 0.16666666666666666666666666666667f;
	mul *= arg;//x4
	co += mul * 0.04166666666666666666666666666667f;
	mul *= arg;//x5
	so += mul * 0.00833333333333333333333333333333f;
	mul *= arg;//x6
	co -= mul * 0.00138888888888888888888888888889f;
	mul *= arg;//x7
	so -= mul * 1.984126984126984126984126984127e-4f;
	mul *= arg;//x8
	co += mul * 2.4801587301587301587301587301587e-5f;
	mul *= arg;//x9
	so += mul * 2.7557319223985890652557319223986e-6f;
	mul *= arg;//x10
	co -= mul * 2.7557319223985890652557319223986e-7f;
	mul *= arg;//x11
	so -= mul * 2.5052108385441718775052108385442e-8f;
	mul *= arg;//x12
	co += mul * 2.0876756987868098979210090321201e-9f;
	if (half_prd & 1) {
		*cout = -co;
		*sout = -so;
	}
	else {
		*cout = co;
		*sout = so;
	}
}

RAM_FUN float sinf_(float arg)
{
	float args = (arg + _pio2) * _1opi;
	int half_prd = ((int)args) - (args < 0.0f);
	arg -= ((float)(half_prd)*_pi);
	float mul = arg;
	arg *= arg;//x2
	float res = mul;
	mul *= arg;//x3
	res -= mul * 0.16666666666666666666666666666667f;
	mul *= arg;//x5
	res += mul * 0.00833333333333333333333333333333f;
	mul *= arg;//x7
	res -= mul * 1.984126984126984126984126984127e-4f;
	mul *= arg;//x9
	res += mul * 2.7557319223985890652557319223986e-6f;
	mul *= arg;//x11
	res -= mul * 2.5052108385441718775052108385442e-8f;
	if (half_prd & 1) {
		return -res;
	}
	else {
		return +res;
	}
}

RAM_FUN float cosf_(float arg)
{
	float args = (arg + _pio2) * _1opi;
	int half_prd = ((int)args) - (args < 0.0f);
	arg -= ((float)(half_prd)*_pi);
	arg *= arg;//x2
	float mul = arg;
	float res = 1.0f - mul * 0.5f;
	mul *= arg;//x4
	res += mul * 0.04166666666666666666666666666667f;
	mul *= arg;//x6
	res -= mul * 0.00138888888888888888888888888889f;
	mul *= arg;//x8
	res += mul * 2.4801587301587301587301587301587e-5f;
	mul *= arg;//x10
	res -= mul * 2.7557319223985890652557319223986e-7f;
	mul *= arg;//x12
	res += mul * 2.0876756987868098979210090321201e-9f;
	if (half_prd & 1) {
		return -res;
	}
	else {
		return res;
	}
}

void armath_init(void)
{
	cos_init();
	atan_init();
}


