% FIGURE 2
%
% We graph a sample path of the SDE 
% 
% 
%    dI_t = [(lambda / N)(N - I_t)I_t - (b + gamma)I_t ] dt 
%           + [(lambda / N)(N - I_t)I_t + (b + gamma)I_t ]^0.5 dW_t,   
%                                                          I(0) = 2
%
% with the adaptive method against the deterministic equation
%
%    dI_t = [(lambda / N)(N - I_t)I_t - (b + gamma)I_t ] dt,
%                                                          I(0) = 2
%
% with Euler's method using N = 100, lambda = 1, gamma = 0.25, b = 0.25.

clear all;

%%%%%% - Parameters - %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Equation constants
beta = 1;
b = 0.25;
N = 100;
g = 0.25;

% Simulation parameters
T = 25;          %-Time
l = 3;           %-Stepsize level
Nde = 100000;    %-Number of points for interpolation
numsims = 1; %-Number of simulations to run

%%%% - Simulations - %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Calculate deterministic equation solution via Euler's method
[ItDE tvalsde] = de(T,beta,b,N,g);

[Itvals tvals] = adem(l,T,beta,b,N,g);

%%%% - Results - %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

figure;
plot(tvals,Itvals, 'b-*', 'LineWidth', 1.5); hold on;
plot(tvalsde,ItDE, 'k--', 'LineWidth', 1.5);
xlabel('t',Interpreter="latex");
ylabel('I_t',Interpreter="latex");
legend('Adaptive','Deterministic','Location','southeast',Interpreter="latex");
fontsize(24,"points")

%%%%%%%%%%%%% - Coefficient functions and adaptive timestep - %%%%%%%%%%%%%


%-Deterministic Euler function---------------------------------------------
function [ItDE tvalsde] = de(T,beta,b,N,g)

Nde = 10000;
hde = T / Nde;

ItDE = zeros(1, Nde);
ItDE(1) = 2;

tvalsde = zeros(1, Nde);
tvalsde(1) = 0;

for i = 1:Nde-1
    ItDE(i+1) = ItDE(i) + ((beta / N)*ItDE(i)*(N-ItDE(i)) - (b + g)*ItDE(i))*hde;
    tvalsde(i+1) = tvalsde(i) + hde;
end

end

%-Adaptive Euler-Maruyama function-----------------------------------------
function [Itvals tvals] = adem(l,T,beta,b,N,g)

told = 0;

dW = 0;
dWvals = [];
dWvals(end+1) = dW;

It = 2;
Itvals = [];
Itvals(end+1) = It;

t = 0;
tvals = [];
tvals(end+1) = t;
numsteps = 0;

while t < T
    numsteps = numsteps + 1;
    told = t;
    h = dt(It,l,beta,b,N,g);
    h = min(h, T - t);
    t = t + h;
    dW = sqrt(h)*randn;
    It = It + drift(It,beta,b,N,g)*h + diffusion(It,beta,b,N,g)*dW;
    It = max(0, min(100, It));

    dWvals(end+1) = dW;
    Itvals(end+1) = It;
    tvals(end+1) = t;
end

end

%------ drift function ---------
function v = drift(q,beta,b,N,g)
v = (beta / N)*q*(N-q)-(b+g)*q;

end

%------ diffusion function ---------
function w = diffusion(q,beta,b,N,g)
w = sqrt((beta / N)*q*(N-q)+(b+g)*q);

end

%------ adaptive timestep ---------
function h = dt(q,l,beta,b,N,g)
w = sqrt((beta / N)*q*(N-q)+(b+g)*q);
h = 0.5^(l) * max(1,(abs(q)) / max(1, 1 + abs(w)^2));

end