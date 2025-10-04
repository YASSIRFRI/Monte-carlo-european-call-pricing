#include<iostream>
#include<random>
#include<cmath>
#include<cstdlib>
#include<iomanip>


#include "constants.h"



std::mt19937 generator(SEED);
std::normal_distribution<double> normal(0.0,1.0);


inline double cdf(double x){
    return  0.5*std::erfc(-x/sqrt(2.0));
}

double price_call_as_expectation(double S0, double r, double vol, double T, double K, int n_paths){
    double payoff_sum = 0;
    double payoff_squared_sum = 0;
    
    for(int i=0;i<n_paths;i++){
        double dw=normal(generator)*sqrt(T);
        double payoff = std::max(S0*exp((r-0.5*vol*vol)*T+vol*dw)-K,0.0);
        payoff_sum += payoff;
        payoff_squared_sum += payoff * payoff;
    }
    
    double avg_payoff = payoff_sum / n_paths;
    double variance = (payoff_squared_sum / n_paths) - avg_payoff * avg_payoff;
    double std_error = sqrt(variance / n_paths);
    std::cout << std::setprecision(10) << "Standard Error: " << std_error << "\n";
    double discounted_avg_payoff = exp(-r*T) * avg_payoff;
    return discounted_avg_payoff;
}

double variance;
double correlation;



double price_call_as_expectation_antivariate(double S0, double r, double vol, double T, double K, int n_paths){
    double payoff=0;
    double C_plus=0, C_minus=0;
    double C_plus_squared=0;
    double C_minus_squared=0;
    double C_product=0;
    double plus,minus;
    double variance=0;
    for(int i=0;i<(n_paths/2);i++){
        double dw=normal(generator)*sqrt(T);
        plus=std::max(S0*exp((r-0.5*vol*vol)*T+vol*dw)-K,0.0);
        minus=std::max(S0*exp((r-0.5*vol*vol)*T-vol*dw)-K,0.0);
        payoff+=(plus+minus);
        variance+=pow(plus+minus,2);
        C_plus+=plus;
        C_minus+=minus;
        C_product+=minus*plus;
        C_plus_squared+=plus*plus;
        C_minus_squared+=minus*minus;
    }
    double avg_payoff=payoff/n_paths;
    double half_paths=n_paths/2;
    C_minus/=half_paths;
    C_plus/=half_paths;
    C_plus_squared/=half_paths;
    C_minus_squared/=half_paths;
    C_product/=half_paths;
    variance/=n_paths;
    variance-=avg_payoff*avg_payoff;
    double std_error=sqrt(variance)/sqrt(n_paths);
    C_plus_squared-=C_plus*C_plus;
    C_minus_squared-=C_minus*C_minus;
    double discounted_avg_payoff=exp(-r*T)*avg_payoff;
    std::cout<<std::setprecision(10)<<"Correlation coeff  : "<<(C_product-C_minus*C_plus)/sqrt(C_minus_squared*C_plus_squared)<<"\n";
    std::cout<<std::setprecision(10)<<"Standard Error  : "<<std_error<<"\n";
    return discounted_avg_payoff;
}


double price_call_control_variate(double S0, double r, double vol, double T, double K, int n_paths){
    
    double payoff_sum=0;
    double stock_sum=0;
    double payoff_stock_sum=0;
    double payoff_squared_sum=0;
    double stock_squared_sum=0;
    
    double expected_stock = S0*exp(r*T);
    
    for(int i=0;i<n_paths;i++){
        double dw=normal(generator)*sqrt(T);
        double ST=S0*exp((r-0.5*vol*vol)*T+vol*dw);
        double payoff=std::max(ST-K,0.0);
        
        payoff_sum+=payoff;
        stock_sum+=ST;
        payoff_stock_sum+=payoff*ST;
        payoff_squared_sum+=payoff*payoff;
        stock_squared_sum+=ST*ST;
    }
    double avg_payoff=payoff_sum/n_paths;
    double avg_stock=stock_sum/n_paths;
    double cov_payoff_stock = (payoff_stock_sum/n_paths) - avg_payoff*avg_stock;
    double var_stock = (stock_squared_sum/n_paths) - avg_stock*avg_stock;
    double var_payoff = (payoff_squared_sum/n_paths) - avg_payoff*avg_payoff;
    double beta = cov_payoff_stock/var_stock;
    double correlation_cv = cov_payoff_stock/sqrt(var_payoff*var_stock);
    double cv_payoff = avg_payoff + beta*(expected_stock - avg_stock);
    double discounted_cv_payoff = exp(-r*T)*cv_payoff;
    std::cout<<std::setprecision(10)<<"Control Variate Correlation: "<<correlation_cv<<"\n";
    std::cout<<std::setprecision(10)<<"Beta: "<<beta<<"\n";
    return discounted_cv_payoff;
}


double price_digital_as_expectation(double S0, double r, double vol, double T, double K, int n_paths){
    
    double payoff=0;
    for(int i=0;i<n_paths;i++){
        double dw=normal(generator)*sqrt(T);
        double ST=S0*exp((r-0.5*vol*vol)*T+vol*dw);
        payoff+=(ST>K) ? 1.0 : 0.0;
    }
    double avg_payoff=payoff/n_paths;
    double discounted_avg_payoff=exp(-r*T)*avg_payoff;
    return discounted_avg_payoff;
}


double price_digital_analytically(double S0, double r, double vol, double T, double K){
    double d2=(std::log(S0/K)+(r-0.5*pow(vol,2))*T)/(vol*sqrt(T));
    return exp(-r*T)*cdf(d2);
}






double price_call_analiticaly(double S0, double r, double vol, double T, double K){
    double d1=(std::log(S0/K)+(r+0.5*pow(vol,2))*T)/(vol*sqrt(T));
    double d2=d1-vol*sqrt(T);

    d1=cdf(d1);
    d2=cdf(d2);
    return S0*d1-K*exp(-r*T)*d2;
}


// double simulate_stock_euler(double S0, double r, double vol){
//     double dt=1.0/(N_STEPS-1);

//     double si=S0;
//     double zi;
//     for(int i=0;i<N_STEPS;i++){
//         zi=normal(generator);
//         si=si*(1+r*dt+vol*sqrt(dt)*zi);
//     }
//     return si;
    
// }



double simulate_stock_euler(double S0, double r, double vol, double T){
    double dt=T/N_STEPS;
    double si=S0;
    for(int i=0;i<N_STEPS;i++){
        double zi=normal(generator);
        si=si*(1+r*dt+vol*sqrt(dt)*zi);
    }
    return si;
}



double simulate_stock_gmb(double S0, double r, double vol){
    double dt=1.0/(N_STEPS-1);

    double si=S0;
    double zi;
    for(int i=0;i<N_STEPS;i++){
        zi=normal(generator);

        si=si*exp((r-0.5*vol*vol)*dt+vol*sqrt(dt)*zi);
    }
    return si;
    
}



double simulate_stock_gbm(double S0, double r, double vol, double T){
    double dt=T/N_STEPS;
    double si=S0;
    for(int i=0;i<N_STEPS;i++){
        double zi=normal(generator);
        si=si*exp((r-0.5*vol*vol)*dt+vol*sqrt(dt)*zi);
    }
    return si;
}



double price_call_numerical(double S0, double r, double vol, double T, double K, int n_paths, bool use_euler){
    double payoff=0;
    for(int i=0;i<n_paths;i++){
        double ST=use_euler ? simulate_stock_euler(S0,r,vol,T) : simulate_stock_gbm(S0,r,vol,T);
        payoff+=std::max(ST-K,0.0);
    }
    payoff/=n_paths;
    return exp(-r*T)*payoff;
}




double price_asian_option(double steps, double S0, double r, double vol,double T, double K, int n_paths){
    //
    
    double price=0;
    double dt=1.0/(N_STEPS-1);

    double dw=0;

    for(int i=0;i<n_paths;i++){
        double mean_price=0;
        for (int j=1;j<=steps;j++){
            dw=normal(generator)*sqrt(T);
            mean_price+=S0*exp((r-0.5*vol*vol)*(T-j*dt)+vol*dw);
        }
        mean_price/=steps;
        price+=std::max(mean_price-K,0.0);
    }







    //discount
    price/=n_paths;
    return price*exp(-r*T);

}


double price_asian_min_option(double steps, double S0, double r, double vol, double T, double K, int n_paths) {
    double price = 0;
    double dt = T / steps;

    for (int i = 0; i < n_paths; i++) {
        double S_current = S0;
        double min_price = S0;
        for (int j = 1; j <= steps; j++) {
            double dw = normal(generator) * sqrt(dt);
            S_current = S_current * exp((r - 0.5 * vol * vol) * dt + vol * dw);
            if (S_current < min_price) min_price = S_current;
        }
        price += std::max(min_price - K, 0.0);
    }
    price /= n_paths;
    return price * exp(-r * T);
}

double price_asian_max_option(double steps, double S0, double r, double vol, double T, double K, int n_paths) {
    double price = 0;
    double dt = T / steps;

    for (int i = 0; i < n_paths; i++) {
        double S_current = S0;
        double max_price = S0;
        for (int j = 1; j <= steps; j++) {
            double dw = normal(generator) * sqrt(dt);
            S_current = S_current * exp((r - 0.5 * vol * vol) * dt + vol * dw);
            if (S_current > max_price) max_price = S_current;
        }
        price += std::max(max_price - K, 0.0);
    }
    price /= n_paths;
    return price * exp(-r * T);
}





int main(){

    std::cout<<"PART B:\n";
    double discounted_avg_payoff= price_call_as_expectation(S0,RISK_FREE_RATE,SIGMA_S,MATURITY_YEAR,STRIKE,N_PATHS);
    std::cout<<std::setprecision(16)<<"Call price estimation as expectation of return: "<<discounted_avg_payoff<<"\n";
    discounted_avg_payoff=price_call_analiticaly(S0,RISK_FREE_RATE,SIGMA_S,MATURITY_YEAR,STRIKE);
    std::cout<<std::setprecision(16)<<"Call price estimation with explicit formula: "<<discounted_avg_payoff<<"\n";


    std::cout<<"PART C:\n";

    std::cout<<"Simulating stock price under risk neutral mesure.\n";
    double si=simulate_stock_euler(S0,RISK_FREE_RATE,SIGMA_S,MATURITY_YEAR);
    std::cout<<std::setprecision(16)<<"Stock price (Euler Update): "<<si<<"\n";
    si=simulate_stock_gmb(S0,RISK_FREE_RATE,SIGMA_S);
    std::cout<<std::setprecision(16)<<"Stock price (GBM Update): "<<si<<"\n";

    double euler=price_call_numerical(S0,RISK_FREE_RATE,SIGMA_S,MATURITY_YEAR,STRIKE,N_PATHS,true);
    std::cout<<std::setprecision(16)<<"Numerical Euler: "<<euler<<"\n";
    double gbm=price_call_numerical(S0,RISK_FREE_RATE,SIGMA_S,MATURITY_YEAR,STRIKE,N_PATHS,false);
    std::cout<<std::setprecision(16)<<"Numerical GBM: "<<gbm<<"\n";




    discounted_avg_payoff=price_call_as_expectation_antivariate(S0,RISK_FREE_RATE,SIGMA_S,MATURITY_YEAR,STRIKE,N_PATHS);
    std::cout<<std::setprecision(16)<<"Call price estimation as expectation of return: "<<discounted_avg_payoff<<"\n";


    std::cout<<"PART D:\n";
    
    discounted_avg_payoff=price_call_control_variate(S0,RISK_FREE_RATE,SIGMA_S,MATURITY_YEAR,STRIKE,N_PATHS);
    std::cout<<std::setprecision(16)<<"Call price estimation with control variate: "<<discounted_avg_payoff<<"\n";

    
    std::cout<<"DIGITAL OPTION:\n";
    
    double digital_mc = price_digital_as_expectation(S0,RISK_FREE_RATE,SIGMA_S,MATURITY_YEAR,STRIKE,N_PATHS);
    std::cout<<std::setprecision(16)<<"Digital option price (Monte Carlo): "<<digital_mc<<"\n";
    double digital_analytical = price_digital_analytically(S0,RISK_FREE_RATE,SIGMA_S,MATURITY_YEAR,STRIKE);
    std::cout<<std::setprecision(16)<<"Digital option price (Analytical): "<<digital_analytical<<"\n";

    double asian_option = price_asian_option(30.0,S0,RISK_FREE_RATE,SIGMA_S,MATURITY_YEAR,STRIKE,N_PATHS);
    std::cout<<std::setprecision(16)<<"Asian option price (MC): "<<asian_option<<"\n";
    double asian_min_option = price_asian_min_option(30.0,S0,RISK_FREE_RATE,SIGMA_S,MATURITY_YEAR,STRIKE,N_PATHS);
    std::cout<<std::setprecision(16)<<"Asian min option price (MC): "<<asian_min_option<<"\n";
    double asian_max_option = price_asian_max_option(30.0,S0,RISK_FREE_RATE,SIGMA_S,MATURITY_YEAR,STRIKE,N_PATHS);
    std::cout<<std::setprecision(16)<<"Asian max option price (MC): "<<asian_max_option<<"\n";




    return 0;
}