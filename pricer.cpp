#include <iostream>
#include <cmath>
#include <vector>
#include <string>
#include <sstream>
#include <map>
#include <functional>
#include <random>
#include <algorithm>
#include <numeric>

// ==================== MATH UTILITIES ====================

double norm_cdf(double x) {
    return 0.5 * erfc(-x / sqrt(2.0));
}

double norm_pdf(double x) {
    return exp(-0.5 * x * x) / sqrt(2.0 * M_PI);
}

// ==================== BLACK-SCHOLES ====================

struct BSResult {
    double price;
    double delta;
    double gamma;
    double theta;
    double vega;
    double rho;
    double vanna;
    double volga;
    double charm;
    double speed;
    double color;
    double ultima;
    double d1;
    double d2;
};

BSResult black_scholes(double S, double K, double T, double r, double sigma, bool is_call, double q = 0.0) {
    BSResult res;
    if (T <= 0) {
        double intrinsic = is_call ? std::max(S - K, 0.0) : std::max(K - S, 0.0);
        res.price = intrinsic;
        res.delta = is_call ? (S > K ? 1.0 : 0.0) : (S < K ? -1.0 : 0.0);
        res.gamma = res.theta = res.vega = res.rho = res.vanna = res.volga = res.charm = res.speed = res.color = res.ultima = 0;
        return res;
    }

    double d1 = (log(S / K) + (r - q + 0.5 * sigma * sigma) * T) / (sigma * sqrt(T));
    double d2 = d1 - sigma * sqrt(T);
    res.d1 = d1;
    res.d2 = d2;

    double Nd1 = norm_cdf(d1), Nd2 = norm_cdf(d2);
    double Nmd1 = norm_cdf(-d1), Nmd2 = norm_cdf(-d2);
    double nd1 = norm_pdf(d1);
    double eqT = exp(-q * T), erT = exp(-r * T);

    if (is_call) {
        res.price = S * eqT * Nd1 - K * erT * Nd2;
        res.delta = eqT * Nd1;
        res.rho = K * T * erT * Nd2 / 100.0;
    } else {
        res.price = K * erT * Nmd2 - S * eqT * Nmd1;
        res.delta = -eqT * Nmd1;
        res.rho = -K * T * erT * Nmd2 / 100.0;
    }

    res.gamma = eqT * nd1 / (S * sigma * sqrt(T));
    res.vega = S * eqT * nd1 * sqrt(T) / 100.0;
    res.theta = (-S * eqT * nd1 * sigma / (2 * sqrt(T))
                 + (is_call ? -1 : 1) * r * K * erT * (is_call ? Nd2 : Nmd2)
                 + (is_call ? 1 : -1) * q * S * eqT * (is_call ? Nd1 : Nmd1)) / 365.0;

    res.vanna = -eqT * nd1 * d2 / sigma;
    res.volga = res.vega * d1 * d2 / sigma;
    res.charm = is_call
        ? eqT * (nd1 * (2*(r-q)*T - d2*sigma*sqrt(T)) / (2*T*sigma*sqrt(T)) - q * Nd1)
        : eqT * (nd1 * (2*(r-q)*T - d2*sigma*sqrt(T)) / (2*T*sigma*sqrt(T)) + q * Nmd1);
    res.charm /= 365.0;
    res.speed = -eqT * nd1 / (S * S * sigma * sqrt(T)) * (d1 / (sigma * sqrt(T)) + 1);
    res.color = -eqT * nd1 / (2 * S * T * sigma * sqrt(T)) * (2*q*T + 1 + d1*(2*(r-q)*T - d2*sigma*sqrt(T)) / (sigma*sqrt(T)));
    res.color /= 365.0;
    res.ultima = -res.vega / (sigma * sigma) * (d1 * d2 * (1 - d1*d2) + d1*d1 + d2*d2);

    return res;
}

double implied_volatility_bs(double market_price, double S, double K, double T, double r, bool is_call, double q = 0.0) {
    double sigma = 0.2;
    for (int i = 0; i < 100; i++) {
        BSResult res = black_scholes(S, K, T, r, sigma, is_call, q);
        double diff = res.price - market_price;
        double vega = res.vega * 100.0;
        if (fabs(vega) < 1e-10) break;
        sigma -= diff / vega;
        if (sigma <= 0) sigma = 1e-6;
        if (fabs(diff) < 1e-8) break;
    }
    return sigma;
}

// ==================== BINOMIAL TREE (CRR) ====================

struct BinomialResult {
    double price;
    double delta;
    double gamma;
    double theta;
};

BinomialResult binomial_crr(double S, double K, double T, double r, double sigma, bool is_call, bool is_american, int N = 200, double q = 0.0) {
    double dt = T / N;
    double u = exp(sigma * sqrt(dt));
    double d = 1.0 / u;
    double p = (exp((r - q) * dt) - d) / (u - d);
    double disc = exp(-r * dt);

    std::vector<double> prices(N + 1);
    std::vector<double> values(N + 1);

    for (int i = 0; i <= N; i++)
        prices[i] = S * pow(u, 2 * i - N);

    for (int i = 0; i <= N; i++) {
        double payoff = is_call ? std::max(prices[i] - K, 0.0) : std::max(K - prices[i], 0.0);
        values[i] = payoff;
    }

    for (int j = N - 1; j >= 0; j--) {
        for (int i = 0; i <= j; i++) {
            double node_price = S * pow(u, 2 * i - j);
            values[i] = disc * (p * values[i + 1] + (1 - p) * values[i]);
            if (is_american) {
                double exercise = is_call ? std::max(node_price - K, 0.0) : std::max(K - node_price, 0.0);
                values[i] = std::max(values[i], exercise);
            }
        }
    }

    BinomialResult res;
    res.price = values[0];

    double h = S * 0.01;
    BinomialResult up = binomial_crr(S + h, K, T, r, sigma, is_call, is_american, N, q);
    BinomialResult dn = binomial_crr(S - h, K, T, r, sigma, is_call, is_american, N, q);
    res.delta = (up.price - dn.price) / (2 * h);
    res.gamma = (up.price - 2 * res.price + dn.price) / (h * h);

    double dT = std::max(T - 1.0/365.0, 0.001);
    BinomialResult th = binomial_crr(S, K, dT, r, sigma, is_call, is_american, N, q);
    res.theta = (th.price - res.price) / (1.0 / 365.0);

    return res;
}

// ==================== MONTE CARLO (GBM) ====================

struct MCResult {
    double price;
    double price_stderr;
    double delta;
    double gamma;
    double vega;
};

MCResult monte_carlo_gbm(double S, double K, double T, double r, double sigma, bool is_call, int N = 50000, double q = 0.0) {
    std::mt19937_64 rng(42);
    std::normal_distribution<double> norm(0.0, 1.0);

    double sum = 0, sum2 = 0;
    double h = S * 0.01;
    double sumU = 0, sumD = 0;
    double dSig = 0.001;
    double sumSig = 0;

    for (int i = 0; i < N; i++) {
        double z = norm(rng);
        auto payoff = [&](double s0) {
            double sT = s0 * exp((r - q - 0.5 * sigma * sigma) * T + sigma * sqrt(T) * z);
            return is_call ? std::max(sT - K, 0.0) : std::max(K - sT, 0.0);
        };
        auto payoff_sig = [&](double sig) {
            double sT = S * exp((r - q - 0.5 * sig * sig) * T + sig * sqrt(T) * z);
            return is_call ? std::max(sT - K, 0.0) : std::max(K - sT, 0.0);
        };

        double pv = payoff(S);
        sum += pv;
        sum2 += pv * pv;
        sumU += payoff(S + h);
        sumD += payoff(S - h);
        sumSig += payoff_sig(sigma + dSig);
    }

    double disc = exp(-r * T);
    MCResult res;
    res.price = disc * sum / N;
    double variance = (sum2 / N - (sum / N) * (sum / N));
    res.price_stderr = disc * sqrt(variance / N);
    res.delta = disc * (sumU - sumD) / (2 * h * N);
    res.gamma = disc * (sumU - 2 * sum + sumD) / (h * h * N);
    res.vega = disc * (sumSig - sum) / (dSig * N) / 100.0;

    return res;
}

// ==================== HESTON MODEL ====================

struct HestonResult {
    double price;
    double price_stderr;
};

HestonResult heston_mc(double S, double K, double T, double r, double v0, double kappa, double theta_h, double xi, double rho_h, bool is_call, int N = 30000, int steps = 100) {
    std::mt19937_64 rng(123);
    std::normal_distribution<double> norm(0.0, 1.0);

    double dt = T / steps;
    double sum = 0, sum2 = 0;

    for (int i = 0; i < N; i++) {
        double S_t = S, v_t = v0;
        for (int j = 0; j < steps; j++) {
            double z1 = norm(rng);
            double z2 = rho_h * z1 + sqrt(1 - rho_h * rho_h) * norm(rng);
            double v_new = std::max(v_t + kappa * (theta_h - v_t) * dt + xi * sqrt(std::max(v_t, 0.0) * dt) * z2, 0.0);
            S_t *= exp((r - 0.5 * v_t) * dt + sqrt(std::max(v_t, 0.0) * dt) * z1);
            v_t = v_new;
        }
        double payoff = is_call ? std::max(S_t - K, 0.0) : std::max(K - S_t, 0.0);
        sum += payoff;
        sum2 += payoff * payoff;
    }

    HestonResult res;
    double disc = exp(-r * T);
    res.price = disc * sum / N;
    double var = (sum2 / N - (sum / N) * (sum / N));
    res.price_stderr = disc * sqrt(var / N);
    return res;
}

// ==================== VASICEK ====================

struct VasicekResult {
    double bond_price;
    double yield;
    double duration;
    double convexity;
};

VasicekResult vasicek_bond(double r0, double a, double b, double sigma_r, double T) {
    double B = (1 - exp(-a * T)) / a;
    double A_exp = exp((b - sigma_r * sigma_r / (2 * a * a)) * (B - T) - sigma_r * sigma_r * B * B / (4 * a));
    double P = A_exp * exp(-B * r0);

    VasicekResult res;
    res.bond_price = P;
    res.yield = -log(P) / T;

    double dr = 0.0001;
    double P_up = exp((b - sigma_r * sigma_r / (2 * a * a)) * ((1 - exp(-a * T)) / a - T) - sigma_r * sigma_r * ((1 - exp(-a * T)) / a) * ((1 - exp(-a * T)) / a) / (4 * a)) * exp(-(1 - exp(-a * T)) / a * (r0 + dr));
    double P_dn = exp((b - sigma_r * sigma_r / (2 * a * a)) * ((1 - exp(-a * T)) / a - T) - sigma_r * sigma_r * ((1 - exp(-a * T)) / a) * ((1 - exp(-a * T)) / a) / (4 * a)) * exp(-(1 - exp(-a * T)) / a * (r0 - dr));

    res.duration = -(P_up - P_dn) / (2 * dr * P);
    res.convexity = (P_up - 2 * P + P_dn) / (dr * dr * P);
    return res;
}

// ==================== CIR ====================

struct CIRResult {
    double bond_price;
    double yield;
    double duration;
    double convexity;
};

CIRResult cir_bond(double r0, double a, double b, double sigma_r, double T) {
    double gamma = sqrt(a * a + 2 * sigma_r * sigma_r);
    double e1 = exp(gamma * T) - 1;
    double denom = (gamma + a) * e1 + 2 * gamma;

    double B = 2 * e1 / denom;
    double A_log = 2 * a * b / (sigma_r * sigma_r) * log(2 * gamma * exp((a + gamma) * T / 2) / denom);
    double P = exp(A_log - B * r0);

    CIRResult res;
    res.bond_price = P;
    res.yield = -log(P) / T;

    double dr = 0.0001;
    auto cir_price = [&](double r) { return exp(A_log - B * r); };
    res.duration = -(cir_price(r0 + dr) - cir_price(r0 - dr)) / (2 * dr * P);
    res.convexity = (cir_price(r0 + dr) - 2 * P + cir_price(r0 - dr)) / (dr * dr * P);
    return res;
}

// ==================== HULL-WHITE ====================

struct HullWhiteResult {
    double bond_price;
    double yield;
    double swaption_price;
};

HullWhiteResult hull_white(double r0, double a, double sigma_r, double T, double T_bond = 10.0) {
    auto B_hw = [&](double t1, double t2) {
        return (1 - exp(-a * (t2 - t1))) / a;
    };
    auto lnA = [&](double t1, double t2) {
        double B = B_hw(t1, t2);
        double f0 = r0;
        return -(B * f0 - sigma_r * sigma_r * B * B * (1 - exp(-2 * a * t1)) / (4 * a));
    };

    double B_val = B_hw(0, T_bond);
    double lnA_val = lnA(0, T_bond);
    double P = exp(lnA_val - B_val * r0);

    HullWhiteResult res;
    res.bond_price = P;
    res.yield = -log(P) / T_bond;

    double sigma_p = sigma_r * sqrt((1 - exp(-2 * a * T)) / (2 * a)) * B_hw(T, T_bond);
    double h = log(P / (1.0 * exp(-r0 * T_bond))) / sigma_p + sigma_p / 2;
    res.swaption_price = P * norm_cdf(h) - exp(-r0 * T_bond) * norm_cdf(h - sigma_p);

    return res;
}

// ==================== DIGITAL OPTIONS ====================

struct DigitalResult {
    double price_cash;
    double price_asset;
    double delta;
    double gamma;
};

DigitalResult digital_option(double S, double K, double T, double r, double sigma, bool is_call, double q = 0.0) {
    double d1 = (log(S / K) + (r - q + 0.5 * sigma * sigma) * T) / (sigma * sqrt(T));
    double d2 = d1 - sigma * sqrt(T);
    double nd2 = norm_cdf(d2), nmd2 = norm_cdf(-d2);
    double nnd2 = norm_pdf(d2);
    double erT = exp(-r * T), eqT = exp(-q * T);

    DigitalResult res;
    res.price_cash = erT * (is_call ? nd2 : nmd2);
    res.price_asset = S * eqT * (is_call ? norm_cdf(d1) : norm_cdf(-d1));
    res.delta = erT * nnd2 / (S * sigma * sqrt(T)) * (is_call ? 1 : -1);
    res.gamma = -erT * nnd2 * d1 / (S * S * sigma * sigma * T) * (is_call ? 1 : -1);
    return res;
}

// ==================== BARRIER OPTIONS ====================

struct BarrierResult {
    double price;
    double delta;
    double gamma;
};

BarrierResult barrier_option(double S, double K, double H, double T, double r, double sigma, const std::string& type, double q = 0.0) {
    double mu = (r - q - 0.5 * sigma * sigma) / (sigma * sigma);

    auto bs_call = [&](double s, double k) {
        return black_scholes(s, k, T, r, sigma, true, q).price;
    };

    double x1 = log(S / K) / (sigma * sqrt(T)) + (1 + mu) * sigma * sqrt(T);
    double x2 = log(S / H) / (sigma * sqrt(T)) + (1 + mu) * sigma * sqrt(T);
    double y1 = log(H * H / (S * K)) / (sigma * sqrt(T)) + (1 + mu) * sigma * sqrt(T);
    double y2 = log(H / S) / (sigma * sqrt(T)) + (1 + mu) * sigma * sqrt(T);

    double erT = exp(-r * T), eqT = exp(-q * T);

    BarrierResult res;
    if (type == "down_out_call" && S > H) {
        double A = S * eqT * norm_cdf(x1) - K * erT * norm_cdf(x1 - sigma * sqrt(T));
        double B_t = S * eqT * norm_cdf(x2) - K * erT * norm_cdf(x2 - sigma * sqrt(T));
        double C = S * eqT * pow(H / S, 2 * (mu + 1)) * norm_cdf(y1) - K * erT * pow(H / S, 2 * mu) * norm_cdf(y1 - sigma * sqrt(T));
        double D = S * eqT * pow(H / S, 2 * (mu + 1)) * norm_cdf(y2) - K * erT * pow(H / S, 2 * mu) * norm_cdf(y2 - sigma * sqrt(T));
        res.price = A - B_t - C + D;
    } else if (type == "down_in_call") {
        double doc = barrier_option(S, K, H, T, r, sigma, "down_out_call", q).price;
        res.price = bs_call(S, K) - doc;
    } else {
        res.price = bs_call(S, K);
    }

    double h = S * 0.01;
    BarrierResult up_res = barrier_option(S + h, K, H, T, r, sigma, type, q);
    BarrierResult dn_res = barrier_option(S - h, K, H, T, r, sigma, type, q);
    res.delta = (up_res.price - dn_res.price) / (2 * h);
    res.gamma = (up_res.price - 2 * res.price + dn_res.price) / (h * h);
    return res;
}

// ==================== HTTP SERVER ====================

#include <sys/socket.h>
#include <netinet/in.h>
#include <unistd.h>
#include <cstring>

std::string url_decode(const std::string& str) {
    std::string result;
    for (size_t i = 0; i < str.size(); i++) {
        if (str[i] == '+') result += ' ';
        else if (str[i] == '%' && i + 2 < str.size()) {
            int hex;
            sscanf(str.substr(i + 1, 2).c_str(), "%x", &hex);
            result += (char)hex;
            i += 2;
        } else result += str[i];
    }
    return result;
}

std::map<std::string, std::string> parse_query(const std::string& query) {
    std::map<std::string, std::string> params;
    std::stringstream ss(query);
    std::string token;
    while (std::getline(ss, token, '&')) {
        size_t eq = token.find('=');
        if (eq != std::string::npos) {
            params[url_decode(token.substr(0, eq))] = url_decode(token.substr(eq + 1));
        }
    }
    return params;
}

double get_param(const std::map<std::string, std::string>& p, const std::string& key, double def = 0.0) {
    auto it = p.find(key);
    if (it == p.end()) return def;
    try { return std::stod(it->second); } catch (...) { return def; }
}

std::string get_str(const std::map<std::string, std::string>& p, const std::string& key, const std::string& def = "") {
    auto it = p.find(key);
    return it == p.end() ? def : it->second;
}

std::string to_json_double(double v) {
    if (std::isnan(v) || std::isinf(v)) return "null";
    char buf[64];
    snprintf(buf, sizeof(buf), "%.6f", v);
    return buf;
}

std::string handle_request(const std::string& path, const std::string& query) {
    auto params = parse_query(query);
    std::string model = get_str(params, "model", "black_scholes");
    std::string json_body;

    if (model == "black_scholes") {
        double S = get_param(params, "S", 100);
        double K = get_param(params, "K", 100);
        double T = get_param(params, "T", 1);
        double r = get_param(params, "r", 0.05);
        double sigma = get_param(params, "sigma", 0.2);
        double q = get_param(params, "q", 0);
        bool is_call = get_str(params, "type", "call") == "call";

        BSResult res = black_scholes(S, K, T, r, sigma, is_call, q);
        json_body = "{\"model\":\"Black-Scholes\","
            "\"price\":" + to_json_double(res.price) +
            ",\"greeks\":{\"delta\":" + to_json_double(res.delta) +
            ",\"gamma\":" + to_json_double(res.gamma) +
            ",\"theta\":" + to_json_double(res.theta) +
            ",\"vega\":" + to_json_double(res.vega) +
            ",\"rho\":" + to_json_double(res.rho) +
            ",\"vanna\":" + to_json_double(res.vanna) +
            ",\"volga\":" + to_json_double(res.volga) +
            ",\"charm\":" + to_json_double(res.charm) +
            ",\"speed\":" + to_json_double(res.speed) +
            ",\"color\":" + to_json_double(res.color) +
            ",\"ultima\":" + to_json_double(res.ultima) +
            "},\"d1\":" + to_json_double(res.d1) +
            ",\"d2\":" + to_json_double(res.d2) + "}";
    }
    else if (model == "binomial") {
        double S = get_param(params, "S", 100), K = get_param(params, "K", 100);
        double T = get_param(params, "T", 1), r = get_param(params, "r", 0.05);
        double sigma = get_param(params, "sigma", 0.2), q = get_param(params, "q", 0);
        int N = (int)get_param(params, "N", 100);
        bool is_call = get_str(params, "type", "call") == "call";
        bool is_american = get_str(params, "exercise", "european") == "american";

        BinomialResult res = binomial_crr(S, K, T, r, sigma, is_call, is_american, N, q);
        json_body = "{\"model\":\"Binomial CRR\","
            "\"price\":" + to_json_double(res.price) +
            ",\"greeks\":{\"delta\":" + to_json_double(res.delta) +
            ",\"gamma\":" + to_json_double(res.gamma) +
            ",\"theta\":" + to_json_double(res.theta) + "}}";
    }
    else if (model == "monte_carlo") {
        double S = get_param(params, "S", 100), K = get_param(params, "K", 100);
        double T = get_param(params, "T", 1), r = get_param(params, "r", 0.05);
        double sigma = get_param(params, "sigma", 0.2), q = get_param(params, "q", 0);
        int N = (int)get_param(params, "N", 10000);
        bool is_call = get_str(params, "type", "call") == "call";

        MCResult res = monte_carlo_gbm(S, K, T, r, sigma, is_call, N, q);
        json_body = "{\"model\":\"Monte Carlo GBM\","
            "\"price\":" + to_json_double(res.price) +
            ",\"stderr\":" + to_json_double(res.price_stderr) +
            ",\"greeks\":{\"delta\":" + to_json_double(res.delta) +
            ",\"gamma\":" + to_json_double(res.gamma) +
            ",\"vega\":" + to_json_double(res.vega) + "}}";
    }
    else if (model == "heston") {
        double S = get_param(params, "S", 100), K = get_param(params, "K", 100);
        double T = get_param(params, "T", 1), r = get_param(params, "r", 0.05);
        double v0 = get_param(params, "v0", 0.04), kappa = get_param(params, "kappa", 2.0);
        double theta_h = get_param(params, "theta", 0.04), xi = get_param(params, "xi", 0.3);
        double rho_h = get_param(params, "rho", -0.7);
        bool is_call = get_str(params, "type", "call") == "call";

        HestonResult res = heston_mc(S, K, T, r, v0, kappa, theta_h, xi, rho_h, is_call);
        json_body = "{\"model\":\"Heston\","
            "\"price\":" + to_json_double(res.price) +
            ",\"stderr\":" + to_json_double(res.price_stderr) +
            ",\"greeks\":{}}";
    }
    else if (model == "vasicek") {
        double r0 = get_param(params, "r0", 0.05), a = get_param(params, "a", 0.3);
        double b = get_param(params, "b", 0.05), sigma_r = get_param(params, "sigma_r", 0.02);
        double T = get_param(params, "T", 5);
        VasicekResult res = vasicek_bond(r0, a, b, sigma_r, T);
        json_body = "{\"model\":\"Vasicek\","
            "\"bond_price\":" + to_json_double(res.bond_price) +
            ",\"yield\":" + to_json_double(res.yield) +
            ",\"greeks\":{\"duration\":" + to_json_double(res.duration) +
            ",\"convexity\":" + to_json_double(res.convexity) + "}}";
    }
    else if (model == "cir") {
        double r0 = get_param(params, "r0", 0.05), a = get_param(params, "a", 0.3);
        double b = get_param(params, "b", 0.05), sigma_r = get_param(params, "sigma_r", 0.02);
        double T = get_param(params, "T", 5);
        CIRResult res = cir_bond(r0, a, b, sigma_r, T);
        json_body = "{\"model\":\"CIR\","
            "\"bond_price\":" + to_json_double(res.bond_price) +
            ",\"yield\":" + to_json_double(res.yield) +
            ",\"greeks\":{\"duration\":" + to_json_double(res.duration) +
            ",\"convexity\":" + to_json_double(res.convexity) + "}}";
    }
    else if (model == "hull_white") {
        double r0 = get_param(params, "r0", 0.05), a = get_param(params, "a", 0.1);
        double sigma_r = get_param(params, "sigma_r", 0.01);
        double T = get_param(params, "T", 1), T_bond = get_param(params, "T_bond", 10);
        HullWhiteResult res = hull_white(r0, a, sigma_r, T, T_bond);
        json_body = "{\"model\":\"Hull-White\","
            "\"bond_price\":" + to_json_double(res.bond_price) +
            ",\"yield\":" + to_json_double(res.yield) +
            ",\"swaption_price\":" + to_json_double(res.swaption_price) +
            ",\"greeks\":{}}";
    }
    else if (model == "digital") {
        double S = get_param(params, "S", 100), K = get_param(params, "K", 100);
        double T = get_param(params, "T", 1), r = get_param(params, "r", 0.05);
        double sigma = get_param(params, "sigma", 0.2), q = get_param(params, "q", 0);
        bool is_call = get_str(params, "type", "call") == "call";
        DigitalResult res = digital_option(S, K, T, r, sigma, is_call, q);
        json_body = "{\"model\":\"Digital\","
            "\"price_cash\":" + to_json_double(res.price_cash) +
            ",\"price_asset\":" + to_json_double(res.price_asset) +
            ",\"greeks\":{\"delta\":" + to_json_double(res.delta) +
            ",\"gamma\":" + to_json_double(res.gamma) + "}}";
    }
    else if (model == "barrier") {
        double S = get_param(params, "S", 110), K = get_param(params, "K", 100);
        double H = get_param(params, "H", 90), T = get_param(params, "T", 1);
        double r = get_param(params, "r", 0.05), sigma = get_param(params, "sigma", 0.2);
        double q = get_param(params, "q", 0);
        std::string barrier_type = get_str(params, "barrier_type", "down_out_call");
        BarrierResult res = barrier_option(S, K, H, T, r, sigma, barrier_type, q);
        json_body = "{\"model\":\"Barrier\","
            "\"price\":" + to_json_double(res.price) +
            ",\"greeks\":{\"delta\":" + to_json_double(res.delta) +
            ",\"gamma\":" + to_json_double(res.gamma) + "}}";
    }
    else {
        json_body = "{\"error\":\"Unknown model\"}";
    }

    return json_body;
}

int main() {
    int server_fd = socket(AF_INET, SOCK_STREAM, 0);
    int opt = 1;
    setsockopt(server_fd, SOL_SOCKET, SO_REUSEADDR, &opt, sizeof(opt));

    // Lire le port depuis la variable d'environnement (obligatoire sur Render)
    const char* port_env = getenv("PORT");
    int port = port_env ? atoi(port_env) : 8765;

    struct sockaddr_in addr{};
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = INADDR_ANY;
    addr.sin_port = htons(port);

    bind(server_fd, (struct sockaddr*)&addr, sizeof(addr));
    listen(server_fd, 10);
    std::cerr << "C++ Pricer backend running on port " << port << "\n";

    while (true) {
        int client_fd = accept(server_fd, nullptr, nullptr);
        if (client_fd < 0) continue;

        char buf[8192] = {};
        read(client_fd, buf, sizeof(buf) - 1);
        std::string request(buf);

        std::string path = "/", query = "";
        size_t first_space = request.find(' ');
        size_t second_space = request.find(' ', first_space + 1);
        if (first_space != std::string::npos && second_space != std::string::npos) {
            std::string full_path = request.substr(first_space + 1, second_space - first_space - 1);
            size_t q_mark = full_path.find('?');
            if (q_mark != std::string::npos) {
                path = full_path.substr(0, q_mark);
                query = full_path.substr(q_mark + 1);
            } else {
                path = full_path;
            }
        }

        std::string body = handle_request(path, query);
        std::string response =
            "HTTP/1.1 200 OK\r\n"
            "Content-Type: application/json\r\n"
            "Access-Control-Allow-Origin: *\r\n"
            "Content-Length: " + std::to_string(body.size()) + "\r\n"
            "Connection: close\r\n\r\n" + body;

        write(client_fd, response.c_str(), response.size());
        close(client_fd);
    }

    close(server_fd);
    return 0;
}