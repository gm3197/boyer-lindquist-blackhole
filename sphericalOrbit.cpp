#include <vector>
#include <string>
#include <cmath>
#include <fstream>
#include <iostream>
#include <tuple>
#include "rk4_adaptive.h"
#include "boyer_lindquist_metric.h"

using namespace std;

vector<tuple<string, double, double, double>> orbits = {
	make_tuple("A", 1.0 + sqrt(2.0), sqrt(11.0 + 8.0*sqrt(2.0)), 0.0),
	make_tuple("B", 1.0 + sqrt(3.0), sqrt(12.0 + 8.0*sqrt(3.0)), -1.0),
	make_tuple("C", 3.0, sqrt(27.0), -2.0),
	make_tuple("D", 1.0 + 2.0*sqrt(2.0), sqrt(-13.0 + 16.0*sqrt(2.0)), -6.0),
	make_tuple("E", 2.0, sqrt(16.0), 1.0)
};

int main() {
	double M = 1.0;
	double a = 1.0;

	double eventHorizonRadius = M + sqrt(M*M - a*a);

	boyer_lindquist_metric metric(a, M);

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

	for (int i = 0; i < orbits.size(); ++i) {
		double r0 = get<1>(orbits[i]);
		double th0 = M_PI/2.0;
		double phi0 = 0.0;
		double u_r0 = 0.0;
		double u_th0 = get<2>(orbits[i]);
		double u_phi0 = get<3>(orbits[i]);
		double t0 = 0.0;

		auto stop = [r0, eventHorizonRadius](double t, const vector<double> &values) {
			double r = values[0];
			return r - r0 > 2.0 // goes to infinity
				|| r - eventHorizonRadius < 10e-5; // falls into event horizon
		};

		vector<double> values0 = {
			r0,
			th0,
			phi0,
			u_r0,
			u_th0,
			u_phi0
		};

		rk4_adaptive rk4(6, 10e-15, 10e-15);
		rk4.integrate(dydx, stop, 10e-3, t0, values0);

		std::ofstream rk4_output("orbit" + get<0>(orbits[i]) + ".csv");
		rk4_output << rk4;
		rk4_output.close();
	}

	return 0;
}
