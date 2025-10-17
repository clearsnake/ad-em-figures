% FIGURE 8
%
% This code is adapted from the code 'adapted.m' from 
% https://people.maths.ox.ac.uk/gilesm/mlmc/ originally for the paper
%
% M.B. Giles, C. Lester, J. Whittle.
% 'Non-nested adaptive timesteps in multilevel Monte Carlo computations'.
% Monte Carlo and Quasi-Monte Carlo Methods 2014, Springer, 2015.
%
% Here, instead of the fixed time interval [0,T] like the standard MLMC 
% method, the different levels have time intervals Tl of different lengths,
% over the time interval [-Tl, 0] as in the paper
%
% W. Fang, M.B. Giles
% 'Adaptive Euler-Maruyama Method for SDEs with Nonglobally Lipschitz Drift'.
% The Annals of Applied Probability, 2020, Vol. 30, No. 2, 526–560
%
% This code requires 'mlmc.m', 'mlmc_test.m', and 'mlmc_plot.m' also from
% https://people.maths.ox.ac.uk/gilesm/mlmc/ in order to run.

function adapted

close all; clear all;
addpath('..');

%
% call mlmc_test to perform MLMC tests
%

N     = 10000;  % samples for convergence tests
L     = 6;      % levels for convergence tests 

N0    = 100;    % initial number of samples on coarsest levels
Lmin  = 2;      % minimum refinement level
Lmax  = 10;     % maximum refinement level

Eps   = [ 0.0005 0.001 0.002 0.005 0.01 ];  % desired accuracies for MLMC calcs

fp = fopen('adapted.txt','w');
mlmc_test(@sde_l, N,L, N0,Eps,Lmin,Lmax, fp);
fclose(fp);

nvert = 3;      % plotting option (1 for slides, 2 for papers, 3 for full set)
mlmc_plot('adapted', nvert);

if(nvert==1)
  figure(1)
  print('-deps2','adapted_a.eps')
  figure(2)
  print('-deps2','adapted_b.eps')
else
  print('-deps2','adapted.eps')
end

%-------------------------------------------------------
%
% level l estimator for SDE with factor 2 refinement
%

function [sums cost] = sde_l(l,N)

D = 1;   % dimension

M = 2;
T = 0;

sums(1:6) = 0;
cost      = 0;

for N1 = 1:10000:N
  N2 = min(10000,N-N1+1);

  % initialise time
  Tl = -(l+1)*log(2);
  Tlminus1 = -(l)*log(2);
  t = Tl*ones(1, N2);
  tf = t;
  tc = Tlminus1*ones(1, N2);

  % initialise timesteps
  hf = zeros(1,N2);
  hc = hf;

  % initial values
  qf = zeros(D,N2);
  qc = qf;

  % initialise Brownian increments
  dWf = zeros(D,N2);
  dWc = dWf;

  if l==0

    while any(t<T)
      cost = cost + sum(t<T);

      t  = tf;
      dW = repmat(sqrt(hf),D,1).*randn(D,N2);

      qf = qf + drift(qf).*repmat(hf,D,1) + 1*dW;
      hf = min( dt(qf,l), T-tf);
      tf = min(tf + hf, T);
    end

  else

    while any(t<T)
      cost = cost + sum(t<T);

      tm = t;
      t  = min(tf,tc);

      dW = repmat(sqrt(t - tm), D, 1) .* randn(D, N2);
   
      dWc = dWc + dW;
      if l > 0
          ind = (t == Tlminus1);
          dWc(:,ind) = 0;
      end
      dWf = dWf + dW;

      ind = find(tf==t);
      if size(ind)>0
        qf(:,ind) = qf(:,ind) + drift(qf(:,ind)).*repmat(hf(ind),D,1) + 1*dWf(:,ind);
        hf(ind) = min( dt(qf(:,ind),l) , T-tf(ind));
        tf(ind) = min(tf(ind) + hf(ind), T);
        dWf(:,ind) = 0;
      end

      ind = find(tc==t);
      if size(ind)>0
        qc(:,ind) = qc(:,ind) + drift(qc(:,ind)).*repmat(hc(ind),D,1) + 1*dWc(:,ind);
        hc(ind) = min( dt(qc(:,ind),l-1) , T-tc(ind));
        tc(ind) = min(tc(ind) + hc(ind), T);
        dWc(:,ind) = 0;
      end
    end
  end

  Pf = sum(abs(qf), 1);
  if (l>0)
    Pc = sum(abs(qc), 1);
  else
    Pc = zeros(1,N2);
  end

  sums(1) = sums(1) + sum(Pf-Pc);
  sums(2) = sums(2) + sum((Pf-Pc).^2);
  sums(3) = sums(3) + sum((Pf-Pc).^3);
  sums(4) = sums(4) + sum((Pf-Pc).^4);
  sums(5) = sums(5) + sum(Pf);
  sums(6) = sums(6) + sum(Pf.^2);
end

%
%------ drift function ---------
%

function v = drift(q)
v = -q - q.^3;

%
%------ adaptive timestep ---------
%

function h = dt(q,l)
hmax = 1;
htemp = max(1, vecnorm(q, inf, 1)) ./ max(1, vecnorm(q + q.^3, inf, 1));
h = (0.5^(l)) * min(hmax,htemp);
