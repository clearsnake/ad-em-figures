% FIGURE 5
%
% We run a simulation of the SIR SDE with the condition 
% beta > lambda + mu + 0.5*sigma^2 for the epidemic to become endemic.

clear all;
lambda = 0.1;
mu = 0.05;
beta = 0.3;
sigma = 0.2;
T = 1000;
l = 3;
told = 0;

% Run simulation
[Stvals Itvals Rtvals tvals] = adem(l,T,lambda,mu,beta,sigma);

% Plot values
plot(tvals,Stvals); hold on;
plot(tvals,Itvals); hold on;
plot(tvals,Rtvals); 
title('Stochastic SIR')
xlabel('t');
ylabel('SIR_t');
legend('Susceptible', 'Infected','Recovered');

%-Adaptive Euler-Maruyama function-----------------------------------------
function [Stvals Itvals Rtvals tvals] = adem(l,T,lambda,mu,beta,sigma)

dW = 0;
dWvals = [];
dWvals(end+1) = dW;

St = 0.975;
It = 0.02;
Rt = 0.05;
Stvals = [];
Itvals = [];
Rtvals = [];
Stvals(end+1) = St;
Itvals(end+1) = It;
Rtvals(end+1) = Rt;

t = 0;
tvals = [];
tvals(end+1) = t;
numsteps = 0;

while t < T
    numsteps = numsteps + 1;
    told = t;
    h = dtSIR(St,It,Rt,lambda,mu,beta,sigma,l,driftS(St,It,Rt,lambda,mu,beta,sigma),driftI(St,It,Rt,lambda,mu,beta,sigma), driftR(St,It,Rt,lambda,mu,beta,sigma));
    h = min(h, T - t);
    t = t + h;
    dW = sqrt(h)*randn;
    St = St + driftS(St,It,Rt,lambda,mu,beta,sigma)*h + diffusionS(St,It,Rt,lambda,mu,beta,sigma)*dW;
    It = It + driftI(St,It,Rt,lambda,mu,beta,sigma)*h + diffusionI(St,It,Rt,lambda,mu,beta,sigma)*dW;
    Rt = Rt + driftR(St,It,Rt,lambda,mu,beta,sigma)*h + diffusionR(St,It,Rt,lambda,mu,beta,sigma)*dW;

    dWvals(end+1) = dW;
    Stvals(end+1) = St;
    Itvals(end+1) = It;
    Rtvals(end+1) = Rt;
    tvals(end+1) = t;
end

end

%------ driftS function ---------
function v = driftS(q,u,v,a,b,c,d)
v = -c*q*u - b*q + b;

end

%------ driftI function ---------
function v = driftI(q,u,v,a,b,c,d)
v = c*q*u-(a+b)*u;

end

%------ driftR function ---------
function v = driftR(q,u,v,a,b,c,d)
v = a*u - b*v;

end

%------ diffusionS function ---------
function w = diffusionS(q,u,v,a,b,c,d)
w = -d*q*u;

end

%------ diffusionI function ---------
function w = diffusionI(q,u,v,a,b,c,d)
w = d*q*u;

end

%------ diffusionR function ---------
function w = diffusionR(q,u,v,a,b,c,d)
w = 0;

end

%------ adaptive timestep ---------
function h = dtSIR(q,u,v,a,b,c,d,l,x,y,z)
SIRt = zeros(1,3);
SIRt(1) = q;
SIRt(2) = u;
SIRt(3) = v;
driftSIRt = zeros(1,3);
driftSIRt(1) = x;
driftSIRt(2) = y;
driftSIRt(3) = z;
h = 0.5^(l+1) * ((max(1, norm(SIRt)^2)) / max(1, norm(driftSIRt)^2));

end