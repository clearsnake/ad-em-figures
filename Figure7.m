% FIGURE 7
%
% We run many simulations of the adaptive, tamed, and implicit EM method
% for the SIR SDE and get the average error at time T and error of maximum 
% value reached over the whole run, with I_t clamped above 0.

clear all;

% Set parameters for number of runs to average over and number of levels
numruns = 100;
L = 5;
T = 1000;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%% - Run method - %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Preallocate result arrays
AvgAdaptiveenderr = zeros(1, L);
AvgAdaptivemaxerr = zeros(1, L);

AvgTamedenderr = zeros(1, L);
AvgTamedmaxerr = zeros(1, L);

AvgImplicitenderr = zeros(1, L);
AvgImplicitmaxerr = zeros(1, L);

avgadsteps = zeros(1, L);
uniformsteps = zeros(1,L);

% Outer loop over different l values
for l = 1:L   

    % Initialise error array for level

    % Adaptive error arrays
    Xadenderr = zeros(1, numruns);
    Xadmaxerr = zeros(1, numruns);

    % Tamed error arrays
    Xtaenderr = zeros(1, numruns);
    Xtamaxerr = zeros(1, numruns);

    % Implicit error arrays
    Ximenderr = zeros(1, numruns);
    Ximmaxerr = zeros(1, numruns);

    % Number of uniform steps
    N = 2^(4+l);

    % Store uniform steps by level
    uniformsteps(l) = N;

    % Initialise array for adaptive steps by level
    adsteps = zeros(1,numruns);

    % Loop many runs
    for n = 1:numruns
        % Run adaptive EM function
        [X1adcvals X2adcvals X3adcvals X1adfvals X2adfvals X3adfvals nSteps tfvals] = adem(l,T);

        % Run tamed EM function
        [X1tafvals X2tafvals X3tafvals X1tacvals X2tacvals X3tacvals] = ta(N,l,T);

        % Run implicit EM function
        [X1imfvals X2imfvals X3imfvals X1imcvals X2imcvals X3imcvals] = im(N,l,T);

        % Store error for this run

        % Adaptive end and max error
        Xadenderr(n) = sqrt((abs(X1adcvals(end) - X1adfvals(end))^2 + abs(X2adcvals(end) - X2adfvals(end))^2 + abs(X3adcvals(end) - X3adfvals(end))^2) / 3);
        Xadmaxerr(n) = sqrt((abs(max(X1adcvals) - max(X1adfvals))^2 + abs(max(X2adcvals) - max(X2adfvals))^2 + abs(max(X3adcvals) - max(X3adfvals))^2) / 3);

        % Tamed end and max error
        Xtaenderr(n) = sqrt((abs(X1tacvals(end) - X1tafvals(end))^2 + abs(X2tacvals(end) - X2tafvals(end))^2 + abs(X3tacvals(end) - X3tafvals(end))^2) / 3);
        Xtamaxerr(n) = sqrt((abs(max(X1tacvals) - max(X1tafvals))^2 + abs(max(X2tacvals) - max(X2tafvals))^2 + abs(max(X3tacvals) - max(X3tafvals))^2) / 3);

        % Implicit end and max error
        Ximenderr(n) = sqrt((abs(X1imcvals(end) - X1imfvals(end))^2 + abs(X2imcvals(end) - X2imfvals(end))^2 + abs(X3imcvals(end) - X3imfvals(end))^2) / 3);
        Ximmaxerr(n) = sqrt((abs(max(X1imcvals) - max(X1imfvals))^2 + abs(max(X2imcvals) - max(X2imfvals))^2 + abs(max(X3imcvals) - max(X3imfvals))^2) / 3);

        % Store adaptive steps for this run
        adsteps(n) = nSteps;

    end

    % Average adaptive steps for all runs
    avgadsteps(l) = mean(adsteps);

    % Compute average error for current l

    % Adaptive end and max error
    AvgAdaptiveenderr(l) = mean(Xadenderr);
    AvgAdaptivemaxerr(l) = mean(Xadmaxerr);

    % Tamed end and max error
    AvgTamedenderr(l) = mean(Xtaenderr);
    AvgTamedmaxerr(l) = mean(Xtamaxerr);

    % Implicit end and max error
    AvgImplicitenderr(l) = mean(Ximenderr);
    AvgImplicitmaxerr(l) = mean(Ximmaxerr);

end

%%%%%%%%%%%%%%%%%%%%%%%% - Plot error for each l - %%%%%%%%%%%%%%%%%%%%%%%%


figure;
loglog(uniformsteps, AvgTamedenderr, 'b-+','linewidth',2); hold on;
loglog(uniformsteps, AvgImplicitenderr,'r--o','linewidth',2); hold on;
loglog(avgadsteps, AvgAdaptiveenderr,'k--*','linewidth',2);
grid on;
title('Error at time T',Interpreter="latex");
xlabel('Number of steps',Interpreter="latex");
ylabel('Error',Interpreter="latex");
legend('Tamed', 'Implicit','Adapted',Interpreter="latex");
%legend('Tamed', 'Adapted',Interpreter="latex");
fontsize(24,"points")

figure;
loglog(uniformsteps, AvgTamedmaxerr, 'b-+','linewidth',2); hold on;
loglog(uniformsteps, AvgImplicitmaxerr,'r--o','linewidth',2); hold on;
loglog(avgadsteps, AvgAdaptivemaxerr,'k--*','linewidth',2);
grid on;
title('Error in sup norm',Interpreter="latex");
xlabel('Number of steps',Interpreter="latex");
ylabel('Error',Interpreter="latex") ;
legend('Tamed', 'Implicit','Adapted',Interpreter="latex");
%legend('Tamed', 'Adapted',Interpreter="latex");
fontsize(24,"points")


%%%%%%%%%%%%% - Coefficient functions and adaptive timestep - %%%%%%%%%%%%%

%-Adaptive Euler-Maruyama function-----------------------------------------
function [X1adcvals X2adcvals X3adcvals X1adfvals X2adfvals X3adfvals nSteps tfvals] = adem(l,T);

% Initialise time and state
t  = 0;
tf = t;
tfvals = [];
tfvals(end+1) = tf;
tc = t;
tcvals = [];
tcvals(end+1) = tc;
nSteps = 0;

hf = 0;
hc = hf;

% Initial values
X1adf = 0.975;
X1adfvals = [];
X1adc = 0.975;
X1adcvals = [];
X2adf = 0.02;
X2adfvals = [];
X2adc = 0.02;
X2adcvals = [];
X3adf = 0;
X3adfvals = [];
X3adc = 0;
X3adcvals = [];

dWf1 = 0;
dWc1 = dWf1;
dWf2 = 0;
dWc2 = dWf2;
dWf3 = 0;
dWc3 = dWf3;

while any(t<T)
    told = t;
    t  = min(tf,tc);

    dW1 = sqrt(t-told)*randn;
    dW2 = sqrt(t-told)*randn;
    dW3 = sqrt(t-told)*randn;

    dWf1 = dWf1 + dW1;
    dWc1 = dWc1 + dW1;
    dWf2 = dWf2 + dW2;
    dWc2 = dWc2 + dW2;
    dWf3 = dWf3 + dW3;
    dWc3 = dWc3 + dW3;

    if t==tf
        X1adf = X1adf + drift1(X1adf, X2adf, X3adf)*hf + diffusion1(X1adf, X2adf, X3adf)*dWf1;
        X2adf = X2adf + drift2(X1adf, X2adf, X3adf)*hf + diffusion2(X1adf, X2adf, X3adf)*dWf2;
        X3adf = X3adf + drift3(X1adf, X2adf, X3adf)*hf + diffusion3(X1adf, X2adf, X3adf)*dWf3;
        % Clamp Xadf above 0
        X1adf = max(0, X1adf);
        X2adf = max(0, X2adf);
        X3adf = max(0, X3adf);
        hf = min(dt(X1adf, X2adf, X3adf, l, drift1(X1adf, X2adf, X3adf), drift2(X1adf, X2adf, X3adf), drift3(X1adf, X2adf, X3adf)),T-tf);
        tf = min(tf + hf, T);
        dWf1 = 0;
        dWf2 = 0;
        dWf3 = 0;
        X1adfvals(end+1) = X1adf;
        X2adfvals(end+1) = X2adf;
        X3adfvals(end+1) = X3adf;
        tfvals(end+1) = tf;
    end

    if t==tc
        nSteps = nSteps + 1;
        X1adc = X1adc + drift1(X1adc, X2adc, X3adc)*hc + diffusion1(X1adc, X2adc, X3adc)*dWc1;
        X2adc = X2adc + drift2(X1adc, X2adc, X3adc)*hc + diffusion2(X1adc, X2adc, X3adc)*dWc2;
        X3adc = X3adc + drift3(X1adc, X2adc, X3adc)*hc + diffusion3(X1adc, X2adc, X3adc)*dWc3;
        % Clamp Xadc above 0
        X1adc = max(0, X1adc);
        X2adc = max(0, X2adc);
        X3adc = max(0, X3adc);
        hc = min(dt(X1adc, X2adc, X3adc, l-1, drift1(X1adc, X2adc, X3adc), drift2(X1adc, X2adc, X3adc), drift3(X1adc, X2adc, X3adc)),T-tc);
        tc = min(tc + hc, T);
        dWc1 = 0;
        dWc2 = 0;
        dWc3 = 0;
        X1adcvals(end+1) = X1adc;
        X2adcvals(end+1) = X2adc;
        X3adcvals(end+1) = X3adc;
        tcvals(end+1) = tc;
    end
end

end

%-Implicit Euler function-----------------------------------------------

function [X1imfvals X2imfvals X3imfvals X1imcvals X2imcvals X3imcvals] = im(N,l,T);

    % Time step sizes
    Nc = N / 2;
    dtf = T / N;
    dtc = T / Nc;

    % Brownian increments
    dWf1 = sqrt(dtf) * randn(1, N);
    dWc1 = dWf1(1:2:end) + dWf1(2:2:end);
    dWf2 = sqrt(dtf) * randn(1, N);
    dWc2 = dWf2(1:2:end) + dWf2(2:2:end);
    dWf3 = sqrt(dtf) * randn(1, N);
    dWc3 = dWf3(1:2:end) + dWf3(2:2:end);

    % Initial values
    X1f = 0.975;
    X1c = 0.975;
    X1imfvals = zeros(1, N);
    X1imcvals = zeros(1, Nc);
    X2f = 0.02;
    X2c = 0.02;
    X2imfvals = zeros(1, N);
    X2imcvals = zeros(1, Nc);
    X3f = 0;
    X3c = 0;
    X3imfvals = zeros(1, N);
    X3imcvals = zeros(1, Nc);

    % Fine path
    for n = 1:N
        [X1f X2f X3f] = imstep(X1f, X2f, X3f, dtf, dWf1(n), dWf2(n), dWf3(n));
        % Clamp above 0
        X1f = max(0, X1f);
        X1imfvals(n) = X1f;
        % Clamp above 0
        X2f = max(0, X2f);
        X2imfvals(n) = X2f;
        % Clamp above 0
        X3f = max(0, X3f);
        X3imfvals(n) = X3f;
    end

    % Coarse path
    for n = 1:Nc
        [X1c X2c X3c] =imstep(X1c, X2c, X3c, dtc, dWc1(n), dWc2(n), dWc3(n));
        % Clamp above 0
        X1c = max(0, X1c);
        X1imcvals(n) = X1c;
        % Clamp above 0
        X2imcvals(n) = X2c;
        % Clamp above 0
        X3c = max(0, X3c);
        X3imcvals(n) = X3c;
    end
end

% Implicit Euler using fsolve
function [X1_next, X2_next, X3_next] = imstep(X1_prev, X2_prev, X3_prev, dt, dW1, dW2, dW3)

    gX1_prev = diffusion1(X1_prev, X2_prev, X3_prev);
    gX2_prev = diffusion2(X1_prev, X2_prev, X3_prev);
    gX3_prev = diffusion3(X1_prev, X2_prev, X3_prev);

    F1 = @(X) X - X1_prev - dt * drift1(X, X2_prev, X3_prev) - dW1 * gX1_prev;
    F2 = @(X) X - X2_prev - dt * drift2(X1_prev, X, X3_prev) - dW2 * gX2_prev;
    F3 = @(X) X - X3_prev - dt * drift3(X1_prev, X2_prev, X) - dW3 * gX3_prev;

    % fsolve options
    opts = optimoptions('fsolve', 'Display', 'off', 'FunctionTolerance', 1e-10);

    X1_next = fsolve(F1, X1_prev, opts);
    X2_next = fsolve(F2, X2_prev, opts);
    X3_next = fsolve(F3, X3_prev, opts);

    X1_next = max(0, X1_next);
    X2_next = max(0, X2_next);
    X3_next = max(0, X3_next);
end

%-Tamed Euler function--------------------------------------------------

function [X1tafvals X2tafvals X3tafvals X1tacvals X2tacvals X3tacvals] = ta(N,l,T);

Nc = N/2;
dtuf = T/N;
dtuc = T/Nc;
dWf1 = sqrt(dtuf) * randn(1, N);
dWc1 = dWf1(1:2:end) + dWf1(2:2:end);
dWf2 = sqrt(dtuf) * randn(1, N);
dWc2 = dWf2(1:2:end) + dWf2(2:2:end);
dWf3 = sqrt(dtuf) * randn(1, N);
dWc3 = dWf3(1:2:end) + dWf3(2:2:end);

% Tamed Euler fine path
X1taf = 0.975;
X1tafvals = zeros(1, N);
X2taf = 0.02;
X2tafvals = zeros(1, N);
X3taf = 0;
X3tafvals = zeros(1, N);
for n = 1:N
    X1taf = X1taf + ((dtuf*drift1(X1taf, X2taf, X3taf)) / (1+dtuf*abs(drift1(X1taf, X2taf, X3taf)))) + diffusion1(X1taf, X2taf, X3taf) * dWf1(n);
    X2taf = X2taf + ((dtuf*drift2(X1taf, X2taf, X3taf)) / (1+dtuf*abs(drift2(X1taf, X2taf, X3taf)))) + diffusion2(X1taf, X2taf, X3taf) * dWf2(n);
    X3taf = X3taf + ((dtuf*drift3(X1taf, X2taf, X3taf)) / (1+dtuf*abs(drift3(X1taf, X2taf, X3taf)))) + diffusion3(X1taf, X2taf, X3taf) * dWf3(n);
    % Clamp Xtaf between 0 and 100
    X1taf = max(0, X1taf);
    % Clamp Xtaf between 0 and 100
    X2taf = max(0, X2taf);
    % Clamp Xtaf between 0 and 100
    X3taf = max(0, X3taf);

    X1tafvals(n) = X1taf;
    X2tafvals(n) = X2taf;
    X3tafvals(n) = X3taf;
end

% Tamed Euler coarse path
X1tac = 0.975;
X1tacvals = zeros(1, Nc);
X2tac = 0.02;
X2tacvals = zeros(1, Nc);
X3tac = 0;
X3tacvals = zeros(1, Nc);
for n = 1:Nc
    X1tac = X1tac + ((dtuf*drift1(X1tac, X2tac, X3tac)) / (1+dtuc*abs(drift1(X1tac, X2tac, X3tac)))) + diffusion1(X1tac, X2tac, X3tac) * dWf1(n);
    X2tac = X2tac + ((dtuf*drift2(X1tac, X2tac, X3tac)) / (1+dtuc*abs(drift2(X1tac, X2tac, X3tac)))) + diffusion2(X1tac, X2tac, X3tac) * dWf2(n);
    X3tac = X3tac + ((dtuf*drift3(X1tac, X2tac, X3tac)) / (1+dtuc*abs(drift3(X1tac, X2tac, X3tac)))) + diffusion3(X1tac, X2tac, X3tac) * dWf3(n);
    % Clamp Xtaf between 0 and 100
    X1tac = max(0, X1tac);
    % Clamp Xtaf between 0 and 100
    X2tac = max(0, X2tac);
    % Clamp Xtaf between 0 and 100
    X3tac = max(0, X3tac);

    X1tacvals(n) = X1tac;
    X2tacvals(n) = X2tac;
    X3tacvals(n) = X3tac;
end

end

%-Explicit Euler-Maruyama function-----------------------------------------

function [X1eufvals X2eufvals X3eufvals X1eucvals X2eucvals X3eucvals] = eu(N,l,T);

Nc = N/2;
dtuf = T/N;
dtuc = T/Nc;
dWf1 = sqrt(dtuf) * randn(1, N);
dWc1 = dWf1(1:2:end) + dWf1(2:2:end);
dWf2 = sqrt(dtuf) * randn(1, N);
dWc2 = dWf2(1:2:end) + dWf2(2:2:end);
dWf3 = sqrt(dtuf) * randn(1, N);
dWc3 = dWf3(1:2:end) + dWf3(2:2:end);

% Tamed Euler fine path
X1euf = 0.975;
X1eufvals = zeros(1, N);
X2euf = 0.02;
X2eufvals = zeros(1, N);
X3euf = 0;
X3eufvals = zeros(1, N);
for n = 1:N
    X1euf = X1euf + drift1(X1euf, X2euf, X3euf)*dtuf + diffusion1(X1euf, X2euf, X3euf) * dWf1(n);
    X2euf = X2euf + drift2(X1euf, X2euf, X3euf)*dtuf + diffusion2(X1euf, X2euf, X3euf) * dWf2(n);
    X3euf = X3euf + drift3(X1euf, X2euf, X3euf)*dtuf + diffusion3(X1euf, X2euf, X3euf) * dWf3(n);
    % Clamp Xtaf between 0 and 100
    X1euf = max(0, X1euf);
    X1eufvals(n) = X1euf;
    % Clamp Xtaf between 0 and 100
    X2euf = max(0, X2euf);
    X2eufvals(n) = X2euf;
    % Clamp Xtaf between 0 and 100
    X3euf = max(0, X3euf);
    X3eufvals(n) = X3euf;
end

% Tamed Euler coarse path
X1euc = 0.975;
X1eucvals = zeros(1, N);
X2euc = 0.02;
X2eucvals = zeros(1, N);
X3euc = 0;
X3eucvals = zeros(1, N);
for n = 1:Nc
    X1euc = X1euc + drift1(X1euc, X2euc, X3euc)*dtuc + diffusion1(X1euc, X2euc, X3euc) * dWc1(n);
    X2euc = X2euc + drift2(X1euc, X2euc, X3euc)*dtuc + diffusion2(X1euc, X2euc, X3euc) * dWc2(n);
    X3euc = X3euc + drift3(X1euc, X2euc, X3euc)*dtuc + diffusion3(X1euc, X2euc, X3euc) * dWc3(n);
    % Clamp above 0
    X1euc = max(0, X1euc);
    X1eucvals(n) = X1euc;
    % Clamp above 0
    X2euc = max(0, X2euc);
    X2eucvals(n) = X2euc;
    % Clamp above 0
    X3euc = max(0, X3euc);
    X3eucvals(n) = X3euc;
end

end

%-Drift function-----------------------------------------------------------
function f = drift1(q,u,v)
lambda = 0.1;
mu = 0.05;
beta = 0.3;
sigma = 0.2;
f = -beta * q * u - mu*q + mu;

end

function f = drift2(q,u,v)
lambda = 0.1;
mu = 0.05;
beta = 0.3;
sigma = 0.2;
f = beta * q * u - (lambda + mu)*u;

end

function f = drift3(q,u,v)
lambda = 0.1;
mu = 0.05;
beta = 0.3;
sigma = 0.2;
f = lambda*u - mu*v;

end

%-Diffusion function-------------------------------------------------------
function w = diffusion1(q,u,v)
lambda = 0.1;
mu = 0.05;
beta = 0.3;
sigma = 0.2;
w = -sigma*q*u;

end

function w = diffusion2(q,u,v)
lambda = 0.1;
mu = 0.05;
beta = 0.3;
sigma = 0.2;
w = sigma*q*u;

end

function w = diffusion3(q,u,v)
w = 0;

end

%------ adaptive timestep ---------
function h = dt(q,u,v,l,x,y,z)
SIRt = zeros(1,3);
SIRt(1) = q;
SIRt(2) = u;
SIRt(3) = v;

driftSIRt = zeros(1,3);
driftSIRt(1) = x;
driftSIRt(2) = y;
driftSIRt(3) = z;

h = 0.5^(l-4) * ((max(1, norm(SIRt)^2)) / max(1, norm(driftSIRt)^2));

end