#include <vector>
#include <cmath>
#include <fstream>
#include <iostream>
#include "rk4_adaptive.h"
#include "boyer_lindquist_metric.h"

using namespace std;

int main() {
	boyer_lindquist_metric metric(0.0, 1.0);

	auto dydx = [&metric] (double t, const vector<double> &values) {
		double r = values[0];
		double th = values[1];
		double u_r = values[3];
		double u_th = values[4];
		double u_phi = values[5];

		metric.computeWithAnalyticalDerivatives(r, th);

		double ut = sqrt(metric.gamma11*u_r*u_r + metric.gamma22*u_th*u_th + metric.gamma33*u_phi*u_phi)/metric.alpha;

		return vector<double>{
			(metric.gamma11*u_r)/ut,
			(metric.gamma22*u_th)/ut,
			((metric.gamma33*u_phi)/ut) - metric.beta3,
			-metric.alpha*ut*metric.d_alpha_dr + u_phi*metric.d_beta3_dr - (u_r*u_r*metric.d_gamma11_dr + u_th*u_th*metric.d_gamma22_dr + u_phi*u_phi*metric.d_gamma33_dr)/(2.0*ut),
			-metric.alpha*ut*metric.d_alpha_dth + u_phi*metric.d_beta3_dth - (u_r*u_r*metric.d_gamma11_dth + u_th*u_th*metric.d_gamma22_dth + u_phi*u_phi*metric.d_gamma33_dth)/(2.0*ut),
			0
		};
	};

	double xi = 0.24904964;
	double r0 = 20;
	double th0 = M_PI/2.0;
	double phi0 = 0.0;

	auto stop = [r0](double t, const vector<double> &values) {
		double r = values[0];
		double u_r = values[3];
		return abs(r - r0) < 10e-2 && u_r > 0.0;
	};

	metric.computeWithAnalyticalDerivatives(r0, th0);

	double u_r0 = -cos(xi)*sqrt(metric.g_11);
	double u_th0 = 0.0;
	double u_phi0 = sin(xi)*sqrt(metric.g_33);

	vector<double> values0 = {
		r0,
		th0,
		phi0,
		u_r0,
		u_th0,
		u_phi0
	};

	double t0 = 0.0;

	rk4_adaptive rk4(6, 10e-15, 10e-15);
	rk4.integrate(dydx, stop, 0.01, t0, values0);

	std::ofstream rk4_output("output.csv");
	rk4_output << rk4;
	rk4_output.close();

	return 0;
}
