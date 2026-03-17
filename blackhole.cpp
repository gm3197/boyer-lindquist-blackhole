#include <vector>
#include <cmath>
#include <fstream>
#include <iostream>
#include <iomanip>
#include "rk4_adaptive.h"
#include "boyer_lindquist_metric.h"

using namespace std;

int main() {
	double M = 1.0;
	double a = 0.99;

	double eventHorizonRadius = M + sqrt(M*M - a*a);

	double accretionDiskRin = 5.0 * M;
	double accretionDiskRout = 20 * M;
	double accretionDiskThickness = M * 1e-1;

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

	double screenWidth = 64.0;
	double screenHeight = 36.0;
	double xStep = 0.25;
	double yStep = 0.25;
	double screenPosD = 300;
	double screenPosTh = (85.0 / 180.0) * M_PI;
	double screenPosPhi = (0 / 180.0) * M_PI;

	double widthPixels = (screenWidth/xStep);
	double heightPixels = (screenHeight/yStep);

	rk4_adaptive rk4(6, 10e-15, 10e-15);

	ofstream ppm("blackhole.ppm");
	ppm << "P3\n" << widthPixels << " " << heightPixels << "\n255" << endl; // ppm image file header

	int frame = 0;
	for (double y = -(screenHeight / 2); y < (screenHeight / 2); y += yStep) 	{
		for (double x = (screenWidth / 2); x > -(screenWidth / 2); x -= xStep) {
			double percent = ((double) frame/(double) (widthPixels*heightPixels))*100.0;
			cout << "Progress: " << setprecision(3) << percent << "%" << endl;

			double alpha = y / screenPosD;
			double beta = x / screenPosD;

			double r0 = sqrt(screenPosD*screenPosD + x*x + y*y);
			double th0 = screenPosTh - alpha;
			double phi0 = screenPosPhi + beta;

			metric.computeWithAnalyticalDerivatives(r0, th0);

			double u_r0 = -sqrt(metric.g_11)*cos(beta)*cos(alpha);
			double u_th0 = sqrt(metric.g_22)*sin(alpha);
			double u_phi0 = sqrt(metric.g_33)*sin(beta)*cos(alpha);

			vector<double> values0 = {
				r0,
				th0,
				phi0,
				u_r0,
				u_th0,
				u_phi0
			};

			auto stop = [screenPosD, eventHorizonRadius, accretionDiskRin, accretionDiskRout, accretionDiskThickness, x, y](double t, const vector<double> &values) {
				double r = values[0];
				double th = values[1];
				double phi = values[2];
				bool stop = (
					r > screenPosD * 1.1 || // off to infinity
					abs(r - eventHorizonRadius) < 1e-2 || // fall into event horizon
					(r > accretionDiskRin && r < accretionDiskRout && abs(r*cos(th)) < accretionDiskThickness) // hit the accretion disk
				);

				return stop;
			};

			rk4.integrate(dydx, stop, 0.01, 0.0, values0);
		
			auto point = rk4.result[rk4.result.size() - 1];
			double r = point[0];
			double th = point[1];
			double u_phi = -point[5];

			if (r > screenPosD * 1.1 || abs(r - eventHorizonRadius) < 1e-2) {
				ppm << "0 0 0 "; // black pixel
			} else if (r > accretionDiskRin && r < accretionDiskRout && abs(r*cos(th)) < accretionDiskThickness) {
				double Omega = 1.0 / (a + pow(r, 3.0/2.0)/sqrt(M));
				double redshiftFactor = (1.0 + Omega*(u_phi/u_phi0))/pow((-metric.g_00 - Omega*Omega*metric.g_33 - 2.0*Omega*metric.g_03), 0.5);
				double brightness = 1.0 / pow(redshiftFactor, 3.0);

				int rgbBrightness = 255.0 * brightness;
				if (rgbBrightness < 0) {
					cout << x << "," << y << endl;
					rgbBrightness = 255;
				}

				ppm << rgbBrightness << " " << rgbBrightness << " " << rgbBrightness << " ";
			} else {
				ppm << "255 0   0   "; // should never hit this, flag erroneous calculation with red pixels
			}

			++frame;
		}
		ppm << endl;
	}

	ppm.close();

	return 0;
}
