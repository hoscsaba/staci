#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include "Agelem.h"
#include "Cso.h"

using namespace std;

Cso::Cso(const string &a_nev, const string &a_cspe_nev, const string &a_cspv_nev,
         const double a_ro, const double a_L, const double a_D,
         const double a_erdesseg, const double a_cl_k, const double a_cl_w,
         const double a_mp) : Agelem(a_nev, a_D * a_D * M_PI / 4., a_mp, a_ro),
                              minor_loss(0.0), friction_model_type(0),
                              check_valve(false) {
  // Kotelezo adatok minden Agelemnel:
  csp_db = 2;
  cspe_nev = a_cspe_nev;
  cspv_nev = a_cspv_nev;
  // hossz, atmero, lambda
  L = a_L;
  D = a_D;
  erdesseg = a_erdesseg;
  f_count = 0;
  cl_k = a_cl_k;
  cl_w = a_cl_w;
  FolyTerf = D * D * M_PI / 4. * L;
  lambda = 0.02;
}

//--------------------------------------------------------------
//! Sets the friction model
/*!
DW (friction_model_type = 0) -> Darcy Wiesenbach
HW (friction_model_type = 1) -> Hazen-Williams
*/
void Cso::Set_friction_model(const string &a_fric_type) {
  if (a_fric_type == "DW")
    friction_model_type = 0;
  else {
    if (a_fric_type == "HW")
      friction_model_type = 1;
    else {
      cout << endl
           << "HIBA! Cso::ComputeHeadloss, ismeretlen surlodasi modell (DW|HW) "
           ": "
           << a_fric_type << endl
           << endl;
    }
  }
}

//--------------------------------------------------------------
Cso::~Cso() {}

//--------------------------------------------------------------
string Cso::Info() {
  ostringstream strstrm;
  strstrm << Agelem::Info();
  strstrm << "\n  kapcsolodas : " << cspe_nev << "(index:" << cspe_index
          << ") --> " << cspv_nev << "(index:" << cspv_index << ")\n";
  strstrm << "       adatok : L=" << L << "[m], D=" << D
          << "[m], erdesseg=" << erdesseg << "[mm], lambda=" << lambda << "[-]";
  strstrm << endl
          << "                klor lebomlasi allando         : cl_k=" << cl_k;
  strstrm << endl
          << "                klor lebomlasi allando a falnal: cl_w=" << cl_w
          << endl;

  return strstrm.str();
}

//--------------------------------------------------------------
double Cso::f(const vector<double> &x) {
    if (closed_link_regularization && (!enabled || CheckValveClosed(x))) return ClosedLinkResidual(x);
  if (!enabled || CheckValveClosed(x))
    return mp;
  double ere, tag1;
  double pe = x[0] * ro * g;
  double pv = x[1] * ro * g;
  double he = x[2];
  double hv = x[3];

  tag1 = ro * g * (hv - he);
  ere = pv - pe + tag1 + ComputeHeadloss();
  f_count++;
  lambda = surlodas();

  // cout << endl << nev << ": tag1 = " << tag1 << ", Aref=" << Aref;
  // cout << endl << "pe=" << pe << ", pv=" << pv << ", he=" << he << ", hv=" << hv << ", f=" << ere;
  // cin.get();

  return ere / ro / g;
}

//--------------------------------------------------------------
vector<double> Cso::df(const vector<double> &x) {
    if (closed_link_regularization && (!enabled || CheckValveClosed(x))) return ClosedLinkDerivative();
  if (!enabled || CheckValveClosed(x))
    return vector<double>{0.0, 0.0, 1.0, 0.0};
  // double pe=x[0]*ro*g;
  // double pv=x[1]*ro*g;
  double he = x[2];
  double hv = x[3];
  vector<double> ere;
  ere.push_back(-ro * g);
  ere.push_back(+ro * g);
  ere.push_back(ComputeHeadlossDerivative());
  ere.push_back(-ro * g * (hv - he));

  for (unsigned int i = 0; i < ere.size(); i++) ere.at(i) /= ro * g;
  return ere;
}

//--------------------------------------------------------------
void Cso::Ini(int mode, double value) {
  if (!enabled)
    Set_mp(0.0);
  else if (mode == 0)
    Set_mp(1.);
  else
    Set_mp(value);
}

//--------------------------------------------------------------
//! Sets the friction coefficient lambda
/*!
Based on the actual friction model (DW, HW) computes the friction coefficient.

For DW (friction_model_type = 0) -> Darcy Wiesenbach model parameter 'erdesseg'
is pipe surface roughness in mm

For HW (friction_model_type = 1) -> Hazen-Williams model parameter 'erdesseg' is
the Hazen-Williamd constant. If the user-supplied value is less tha 10, it is
overwritten to 10.

For any of these models, if parameter erdesseg is negative, it is assumed that
lambda=-erdesseg
*/
double Cso::surlodas() {
  double v_min = 0.001;
  double v = mp / ro / (D * D * pi / 4);
  if (fabs(v) < v_min) v = v_min;
  double nu = 1e-6;
  double lambda_min = 0.001;
  double lambda_max = 64. / 0.1;
  double dp;

  if (friction_model_type == 0)  // Darcy-Wiesenbach
  {
    if (erdesseg <= 0)
      lambda = -erdesseg;
    else {
      //if (f_count >= 0) {

      double Re = fabs(v) * D / nu;

      double hiba = 1.0e10, ize = 0.0, lambda_uj = 0.0;
      unsigned int i = 0;
      while ((hiba > 1e-6) && (i < 20)) {
        if (Re < 2300)
          lambda_uj = 64. / Re;
        else {
          ize = -2.0 *
                log10(erdesseg / 1000 / D / 3.71 + 2.51 / Re / sqrt(lambda));
          lambda_uj = 1 / ize / ize;
        }

        if (lambda_uj < lambda_min)
          lambda_uj = lambda_min;
        if (lambda > lambda_max)
          lambda_uj = lambda_max;

        hiba = fabs((lambda - lambda_uj) / lambda);
        lambda = lambda_uj;

        i++;
      }
      /*if (i > 8)
      cout << endl
      << endl
      << "WARNING: " << nev << endl
      << "\t\t pipe " << nev
      << " friction factor coefficient iteration #" << i;
      } else
      lambda = 0.02;*/
      /*}*/
    }
  }
  //}

  if (friction_model_type == 1)  // Hazen-Williams, C_factor around 100
  {
    if (erdesseg <= 0)
      lambda = -erdesseg;
    else {
      if (f_count >= 0) {
        // v=0.849*C_factor*Rh^0.63*s^0.54
        // s= h'/L
        /*double C_factor=100;*/
        // double Rh = D / 4; // A/K=(D^2*pi/4)/(D*pi)=D/4
        double C_factor = erdesseg;
        double C_MIN = 1.;

        if (C_factor < C_MIN) {
          cout << endl
               << "\tWARNING: "
               << " pipe " << nev
               << " friction factor is set to Hazen - Williams but the friction "
               "factor is too small (C_HW = "
               << C_factor << ").";
          cout << " -> OVERRIDING by C_HW = 10.";
          C_factor = C_MIN;
          erdesseg = C_MIN;
        }

        dp = L / pow(C_factor, 1.85) / pow(D, 4.87) * 7.88 / pow(0.85, 1.85) *
             pow(fabs(v * Aref), 0.85) * (v * Aref) * ro * g;

        lambda = fabs(dp / (L / D * ro / 2 * v * fabs(v)));

      } else
        lambda = 0.02;
    }
  }

  //cout << endl << nev << ": Re = "<<fabs(v)*D/nu<<", lambda = " << lambda << endl;
  //    cin.get();

  /* if (fabs(lambda) < lambda_min) {
  cout << endl << "\t WARNING: " << nev << ": v = " << v << "m / s, ";
      cout << "erdesseg = " << erdesseg;
          cout << "lambda = " << lambda << " < " << lambda_min << ", overriding by " << lambda_min;
              lambda = lambda_min;
              // cin.get();
            }

              if (fabs(lambda) > lambda_max) {
      cout << endl << "\t WARNING: " << nev << ": v = " << v << "m / s, ";
                  cout << "erdesseg = " << erdesseg;
                      cout << " lambda = " << lambda << " > " << lambda_max << ", overriding by " << lambda_max;
                          lambda = lambda_max;
                          // cin.get();
                        }*/

  return lambda;
}

//--------------------------------------------------------------
double Cso::Get_dprop(const string &mit) {
  double out = 0.0;
  if (mit == "Aref")
    out = Aref;
  else if (mit == "lambda")
    out = lambda;
  else if ((mit == "diameter") || (mit == "D"))
    out = D;
  else if ((mit == "length") || (mit == "L"))
    out = L;
  else if (mit == "Rh")
    out = D / 2.;
  else if (mit == "cl_k")
    out = cl_k;
  else if (mit == "cl_w")
    out = cl_w;
  else if ((mit == "erdesseg") || (mit == "friction_coeff"))
    out = erdesseg;
  else if (mit == "minor_loss")
    out = minor_loss;
  else if (mit == "status")
    out = enabled ? 1.0 : 0.0;
  else if (mit == "check_valve")
    out = check_valve ? 1.0 : 0.0;
  else if (mit == "headloss")
    out = fabs(ComputeHeadloss() / ro / g);
  else if (mit == "headloss_per_unit_length")
    out = fabs(ComputeHeadloss() / ro / g / L);
  else if (mit == "mass_flow_rate")
    out = mp;
  else if ((mit == "concentration") || (mit == "konc_atlag"))
    out = konc_atlag;
  else {
    cout << endl
         << "HIBA! Cso::Get_dprop(mit), ismeretlen bemenet: mit = " << mit << endl
         << endl;
    cout << endl << "Name of pipe: " << nev << endl;
    cin.get();
  }
  return out;
}

//--------------------------------------------------------------
double Cso::Get_dfdmu(const string &mit) {
  // Closed-pipe flow equations, including regularization, do not depend on
  // diameter/roughness. Calibration must differentiate the equation solved.
  if (!enabled && (mit == "diameter" || mit == "friction_coeff")) return 0.0;
  double out = 0.0;
  if (mit == "diameter") {
    // Differentiate the actual selected pipe law.  The former D^-5 formula
    // omitted the diameter dependence of the Darcy friction factor and did
    // not represent Hazen-Williams or minor losses consistently.
    const double original_diameter = D;
    const double original_lambda = lambda;
    const double delta = max(abs(D) * 1.0e-5, 1.0e-8);
    Set_dprop("diameter", original_diameter + delta);
    lambda = original_lambda;
    const double plus = ComputeHeadloss();
    Set_dprop("diameter", original_diameter - delta);
    lambda = original_lambda;
    const double minus = ComputeHeadloss();
    Set_dprop("diameter", original_diameter);
    lambda = original_lambda;
    out = (plus - minus) / (2.0 * delta);
  }
  else if (mit == "friction_coeff") {
    // equation: f(friction_coeff) = 0 = pv - pe + tag1 + ComputeHeadloss();
    // out = -L / pow(D, 5) * 8 / ro / pow(pi, 2) * mp *
    // abs(mp);  // Pa/m
    double old_erdesseg = erdesseg;
    double f0 = ComputeHeadloss();
    double delta_erdesseg = erdesseg * 0.01;
    erdesseg += delta_erdesseg;
    double f1 = ComputeHeadloss();
    out = (f1 - f0) / delta_erdesseg;
    erdesseg = old_erdesseg;

    // cout << endl << " out = " << out
    //      << "Get_dfdmu -> f0 = " << f0 << ", f1 = " << f1
    //      << ", (f1 - f0) / (Delta) = " << out;
    // cin.get();

    // out = deriv;
  } else {
    cout << endl
         << "HIBA! Cso::Get_dfdmu(mit), ismeretlen bemenet: mit = " << mit << endl
         << endl;
    cout << endl << "Name of pipe: " << nev << endl;
    out = 0.0;
  }
  return out / ro / g;  // Itt osztom vissza ro*g-vel
}

//--------------------------------------------------------------
void Cso::Set_dprop(const string &mit, double mire) {
  if (mit == "diameter") {
    D = mire;
    Aref = D * D * M_PI / 4.;
    FolyTerf = Aref * L;
  } else if ((mit == "concentration") || (mit == "konc_atlag")) {
    konc_atlag = mire;
  }
  else if ((mit == "erdesseg") || (mit == "friction_coeff")) {
    erdesseg = mire;
  } else if (mit == "cl_k") {
    cl_k = mire;
  } else if (mit == "cl_w") {
    cl_w = mire;
  } else if (mit == "minor_loss") {
    if (mire < 0.0)
      throw invalid_argument("Pipe minor-loss coefficient cannot be negative.");
    minor_loss = mire;
  } else if (mit == "status") {
    Set_enabled(mire != 0.0);
  } else {
    cout << endl
         << "HIBA! Cso::Set_dprop(mit), ismeretlen bemenet: mit = " << mit << endl
         << endl;
  }
}

//--------------------------------------------------------------
//! Computes the head loss in Pa
/*!
dp'=lambda*L/D*ro/2*v*fabs(v)
*/
// EPANET 2.2 pipe equations in SI. Native SPR equations retain their legacy model.
// H-W exponents/coefficient and D-W transition interpolation follow the
// published EPANET hydraulic algorithms (OWA hydcoeffs.c, MIT license;
// see tests/public_networks/licenses/OWA-EPANET-MIT.txt).
double Cso::EpanetHeadloss(double flow) const {
  const double q = std::abs(flow);
  const double minor = 0.02517 * std::pow(0.3048, 5) /
      std::pow(0.028316846592, 2) * minor_loss / std::pow(D, 4) * q * flow;
  if (friction_model_type == 1) {
    const double coefficient = 4.727 * std::pow(0.3048, 4.871) /
        std::pow(0.028316846592, 1.852);
    const double resistance = coefficient * L / std::pow(erdesseg, 1.852) / std::pow(D, 4.871);
    const double minimum_gradient = 1e-7 * 0.3048 / 0.028316846592;
    if (1.852 * resistance * std::pow(q, 0.852) < minimum_gradient)
      return minimum_gradient * flow + minor;
    return resistance * std::pow(q, 0.852) * flow + minor;
  }
  const double area = M_PI * D * D / 4.0;
  const double reynolds = q * D / area / epanet_viscosity;
  const double resistance = L / (2.0 * 32.2 * 0.3048 * D * area * area);
  if (reynolds <= 2000.0)
    return 16.0 * M_PI * epanet_viscosity * D * resistance * flow + minor;
  const double roughness = erdesseg / 1000.0 / D;
  double friction;
  if (reynolds >= 4000.0) {
    const double x = std::log10(roughness / 3.7 + 5.74 / std::pow(reynolds, 0.9));
    friction = 0.25 / (x*x);
  } else {
    const double y2 = roughness / 3.7 + 3.28895476345399058690e-3;
    const double y3 = -2.0 / std::log(10.0) * std::log(y2);
    const double fa = 1.0 / (y3*y3);
    const double fb = (2.0 - 5.14214965799093883760e-3 / (y2*y3)) * fa;
    const double t = reynolds / 2000.0;
    friction = (7*fa-fb) + t*((0.128-17*fa+2.5*fb) +
        t*((-0.128+13*fa-2*fb) + t*(0.032-3*fa+0.5*fb)));
  }
  return resistance * friction * q * flow + minor;
}

double Cso::ComputeHeadloss() {
  if (epanet_hydraulics) return ro * g * EpanetHeadloss(mp / ro);
  double v = mp / ro / Aref;
  const double resistance = surlodas() * L / D + minor_loss;
  return resistance * ro / 2. * v * fabs(v);
}

//--------------------------------------------------------------
//! Computes the head loss derivative w.r.t. mass flow rate
/*!
dp'=lambda*L/D*ro/2*v*fabs(v)
d dp'/dmp=lambda*L/D*ro/2*1/(ro*A)^2*abs(v)
*/

double Cso::ComputeHeadlossDerivative() {
  if (epanet_hydraulics) {
    const double q = mp / ro;
    const double step = std::max(1e-10, std::abs(q) * 1e-5);
    return g * (EpanetHeadloss(q + step) - EpanetHeadloss(q - step)) / (2 * step);
  }
  if (friction_model_type == 1 && erdesseg > 0.0) {
    // Hazen-Williams is proportional to mp*|mp|^0.85.  Treating it as the
    // quadratic Darcy-Weisbach law biases both Newton's Jacobian and all
    // implicit sensitivities derived from that Jacobian.
    if (abs(mp) < 1.0e-14)
      return 0.0;
    return 1.85 * abs(ComputeHeadloss() / mp);
  }
  const double resistance = surlodas() * L / D + minor_loss;
  return resistance * abs(mp) / (ro * Aref * Aref);  // Pa/(kg/s)
}

//--------------------------------------------------------------
bool Cso::CheckValveClosed(const vector<double> &x) const {
  if (!check_valve)
    return false;
  const double upstream_total_head = x[0] + x[2];
  const double downstream_total_head = x[1] + x[3];
  return mp <= 0.0 && upstream_total_head <= downstream_total_head;
}
