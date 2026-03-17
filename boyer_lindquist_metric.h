#include <cmath>

using namespace std;

struct boyer_lindquist_metric {
	double a, M;
	double alpha, beta3;
	double gamma11, gamma22, gamma33; // components of upper gamma^ij
	double g_00, g_03, g_11, g_22, g_33; // components of lower g_\mu\nu
	double d_alpha_dr, d_beta3_dr, d_gamma11_dr, d_gamma22_dr, d_gamma33_dr;
	double d_alpha_dth, d_beta3_dth, d_gamma11_dth, d_gamma22_dth, d_gamma33_dth;

	boyer_lindquist_metric(double a0, double M0): a(a0), M(M0) {}

	void computeWithNumericalDerivatives(double r, double th, double h) {
		computeNonDerivates(r, th);

		boyer_lindquist_metric finiteDifferenceR(a, M);
		finiteDifferenceR.computeNonDerivates(r + h, th);

		d_alpha_dr = (finiteDifferenceR.alpha - alpha) / h;
		d_beta3_dr = (finiteDifferenceR.beta3 - beta3) / h;
		d_gamma11_dr = (finiteDifferenceR.gamma11 - gamma11) / h;
		d_gamma22_dr = (finiteDifferenceR.gamma22 - gamma22) / h;
		d_gamma33_dr = (finiteDifferenceR.gamma33 - gamma33) / h;

		boyer_lindquist_metric finiteDifferenceTh(a, M);
		finiteDifferenceTh.computeNonDerivates(r, th + h);

		d_alpha_dth = (finiteDifferenceTh.alpha - alpha) / h;
		d_beta3_dth = (finiteDifferenceTh.beta3 - beta3) / h;
		d_gamma11_dth = (finiteDifferenceTh.gamma11 - gamma11) / h;
		d_gamma22_dth = (finiteDifferenceTh.gamma22 - gamma22) / h;
		d_gamma33_dth = (finiteDifferenceTh.gamma33 - gamma33) / h;
	}

	void computeWithAnalyticalDerivatives(double r, double th) {
		computeNonDerivates(r, th);

		/*
		 * These analytical solutions calculated with maxima
		 */

		d_alpha_dr = r*pow(pow(a,2.0)*pow(cos(th),2.0)+pow(r,2.0),(-1.0)/2.0)*pow((pow(r,2.0)-2.0*M*r+pow(a,2.0))*pow(pow(pow(r,2.0)+pow(a,2.0),2.0)-pow(a,2.0)*(pow(r,2.0)-2.0*M*r+pow(a,2.0))*pow(sin(th),2.0),-1.0),1.0/2.0)+(pow(pow(a,2.0)*pow(cos(th),2.0)+pow(r,2.0),1.0/2.0)*((2.0*r-2.0*M)*pow(pow(pow(r,2.0)+pow(a,2.0),2.0)-pow(a,2.0)*(pow(r,2.0)-2.0*M*r+pow(a,2.0))*pow(sin(th),2.0),-1.0)-(pow(r,2.0)-2.0*M*r+pow(a,2.0))*(4.0*r*(pow(r,2.0)+pow(a,2.0))-pow(a,2.0)*(2.0*r-2.0*M)*pow(sin(th),2.0))*pow(pow(pow(r,2.0)+pow(a,2.0),2.0)-pow(a,2.0)*(pow(r,2.0)-2.0*M*r+pow(a,2.0))*pow(sin(th),2.0),-2.0))*pow((pow(r,2.0)-2.0*M*r+pow(a,2.0))*pow(pow(pow(r,2.0)+pow(a,2.0),2.0)-pow(a,2.0)*(pow(r,2.0)-2.0*M*r+pow(a,2.0))*pow(sin(th),2.0),-1.0),(-1.0)/2.0))/2.0;
		d_alpha_dth = pow(a,2.0)*pow(pow(r,2.0)-2.0*M*r+pow(a,2.0),2.0)*cos(th)*sin(th)*pow(pow(a,2.0)*pow(cos(th),2.0)+pow(r,2.0),1.0/2.0)*pow(pow(pow(r,2.0)+pow(a,2.0),2.0)-pow(a,2.0)*(pow(r,2.0)-2.0*M*r+pow(a,2.0))*pow(sin(th),2.0),-2.0)*pow((pow(r,2.0)-2.0*M*r+pow(a,2.0))*pow(pow(pow(r,2.0)+pow(a,2.0),2.0)-pow(a,2.0)*(pow(r,2.0)-2.0*M*r+pow(a,2.0))*pow(sin(th),2.0),-1.0),(-1.0)/2.0)-pow(a,2.0)*cos(th)*sin(th)*pow(pow(a,2.0)*pow(cos(th),2.0)+pow(r,2.0),(-1.0)/2.0)*pow((pow(r,2.0)-2.0*M*r+pow(a,2.0))*pow(pow(pow(r,2.0)+pow(a,2.0),2.0)-pow(a,2.0)*(pow(r,2.0)-2.0*M*r+pow(a,2.0))*pow(sin(th),2.0),-1.0),1.0/2.0);

		d_beta3_dr = 2.0*M*a*r*(4.0*r*(pow(r,2.0)+pow(a,2.0))-pow(a,2.0)*(2.0*r-2.0*M)*pow(sin(th),2.0))*pow(pow(pow(r,2.0)+pow(a,2.0),2.0)-pow(a,2.0)*(pow(r,2.0)-2.0*M*r+pow(a,2.0))*pow(sin(th),2.0),-2.0)-2.0*M*a*pow(pow(pow(r,2.0)+pow(a,2.0),2.0)-pow(a,2.0)*(pow(r,2.0)-2.0*M*r+pow(a,2.0))*pow(sin(th),2.0),-1.0);
		d_beta3_dth = -4.0*M*pow(a,3.0)*r*(pow(r,2.0)-2.0*M*r+pow(a,2.0))*cos(th)*sin(th)*pow(pow(pow(r,2.0)+pow(a,2.0),2.0)-pow(a,2.0)*(pow(r,2.0)-2.0*M*r+pow(a,2.0))*pow(sin(th),2.0),-2.0);

		d_gamma11_dr = (2.0*r-2.0*M)*pow(pow(a,2.0)*pow(cos(th),2.0)+pow(r,2.0),-1.0)-2.0*r*(pow(r,2.0)-2.0*M*r+pow(a,2.0))*pow(pow(a,2.0)*pow(cos(th),2.0)+pow(r,2.0),-2.0);
		d_gamma11_dth = 2.0*pow(a,2.0)*(pow(r,2.0)-2.0*M*r+pow(a,2.0))*cos(th)*sin(th)*pow(pow(a,2.0)*pow(cos(th),2.0)+pow(r,2.0),-2.0);

		d_gamma22_dr = -2.0*r*pow(pow(a,2.0)*pow(cos(th),2.0)+pow(r,2.0),-2.0);
		d_gamma22_dth = 2.0*pow(a,2.0)*cos(th)*sin(th)*pow(pow(a,2.0)*pow(cos(th),2.0)+pow(r,2.0),-2.0);

		d_gamma33_dr = 2.0*r*pow(sin(th),-2.0)*pow(pow(pow(r,2.0)+pow(a,2.0),2.0)-pow(a,2.0)*(pow(r,2.0)-2.0*M*r+pow(a,2.0))*pow(sin(th),2.0),-1.0)-(pow(a,2.0)*pow(cos(th),2.0)+pow(r,2.0))*pow(sin(th),-2.0)*(4.0*r*(pow(r,2.0)+pow(a,2.0))-pow(a,2.0)*(2.0*r-2.0*M)*pow(sin(th),2.0))*pow(pow(pow(r,2.0)+pow(a,2.0),2.0)-pow(a,2.0)*(pow(r,2.0)-2.0*M*r+pow(a,2.0))*pow(sin(th),2.0),-2.0);
		d_gamma33_dth = (-2.0*pow(a,2.0)*cos(th)*pow(sin(th),-1.0)*pow(pow(pow(r,2.0)+pow(a,2.0),2.0)-pow(a,2.0)*(pow(r,2.0)-2.0*M*r+pow(a,2.0))*pow(sin(th),2.0),-1.0))-2.0*cos(th)*(pow(a,2.0)*pow(cos(th),2.0)+pow(r,2.0))*pow(sin(th),-3.0)*pow(pow(pow(r,2.0)+pow(a,2.0),2.0)-pow(a,2.0)*(pow(r,2.0)-2.0*M*r+pow(a,2.0))*pow(sin(th),2.0),-1.0)+2.0*pow(a,2.0)*(pow(r,2.0)-2.0*M*r+pow(a,2.0))*cos(th)*(pow(a,2.0)*pow(cos(th),2.0)+pow(r,2.0))*pow(sin(th),-1.0)*pow(pow(pow(r,2.0)+pow(a,2.0),2.0)-pow(a,2.0)*(pow(r,2.0)-2.0*M*r+pow(a,2.0))*pow(sin(th),2.0),-2.0);
	}

private:
	void computeNonDerivates(double r, double th) {
		double sinThSquared = sin(th)*sin(th);
		double cosThSquared = cos(th)*cos(th);

		double rhoSquared = r*r + a*a*cosThSquared;
		double delta = r*r + a*a - 2.0*M*r;
		double sigma = (r*r + a*a)*(r*r + a*a) - a*a*delta*sinThSquared;
		alpha = sqrt((rhoSquared*delta)/sigma);

		g_00 = ((2.0 * M * r)/rhoSquared) - 1.0;
		g_03 = -(2.0*M*a*r*sinThSquared)/rhoSquared;
		g_11 = rhoSquared/delta;
		g_22 = rhoSquared;
		g_33 = (sigma*sinThSquared)/rhoSquared;

		gamma11 = 1.0/g_11;
		gamma22 = 1.0/g_22;
		gamma33 = 1.0/g_33;
		beta3 = gamma33*g_03;
	}
};
