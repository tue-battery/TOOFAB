%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% V1.5.6 
%
%
% Simulation of the DFN model
% 
% Inputs: 
%    - input_current: Contains information about the current profile. This 
%      field can be provided either as a scalar representing the desired 
%      applied current from time 0 to tf, an array which 
%      contains the current levels at each specified sample time (this array can 
%      also include an associated temperature profile as a third column), or as a
%      function which takes the output voltage, current, concentration and 
%      potentials, and the parameters as input and mainly provides the 
%      current as output. The latter form is especially useful when the
%      battery is desired to be controlled in closed-loop. Example 
%      functions for input_current are provided with the toolbox.
%    - final_time: Simulation time in seconds.
%    - init_cond: Specifies the initial condition, which can be either an 
%      initial state-of-charge, as a value between 0 and 1, an initial
%      voltage, or a MATLAB struct where the initial condition for 
%      a non-steady-state c_s, c_e, and T can be specified. Further 
%      details on how init_cond can be specified can be found in 
%      the documentation of the toolbox.
%    - param: Can be used to change user-configurable parameters, such as
%      all the model parameters, and simulation parameters, e.g., the
%      temporal and spatial grid discretization variables. Note that this 
%      field is optional, and a default set of parameters is already 
%      contained in the DFN function. 
% 
% Outputs:
%    - out: Struct containing all the output variables, such as the output voltage, the 
%      concentrations and the potentials.
%
% This file is a part of the TOOlbox for FAst Battery simulation (TOOFAB)
% Github: https://github.com/tue-battery/TOOFAB
%
% Authors: Francis le Roux (f.a.l.le.roux@tue.nl), Zuan Khalik 
%
% TOOFAB is licensed under the BSD 3-Clause License
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function out = DFN(input,final_time,init_cond,varargin)
p = default_parameters();

if nargin>3
    p = process_param(p,varargin{1}); 
end

if length(init_cond)>1
    p.ageing = 1;
end
par_or = p;
time_max = final_time; 
if isa(input,'function_handle')
    input_mode = 2; 
    i_app = 0; 
elseif size(input,2)==2
    input_mode = 1; 
    F_current = griddedInterpolant(input(:,1),input(:,2),p.current_interp,p.current_extrap); 
    i_app = F_current(0); 
elseif size(input,2)==3
    input_mode = 1;
    F_current = griddedInterpolant(input(:,1),input(:,2),p.current_interp,p.current_extrap);
    i_app = F_current(0);
    F_temperature = griddedInterpolant(input(:,1),input(:,3),p.current_interp,p.current_extrap);
elseif isscalar(input)
    input_mode = 0;
    i_app = input;
else
    error('input not specified correctly, please check the documentation for the proper specification of input')
end
% Suppress warnings about (nearly) singular matrices in the linear solves
warning('off','MATLAB:nearlySingularMatrix');
warning('off','MATLAB:illConditionedMatrix');

% Warn where simplification 2 ignores a dependence of a parameter. static_T lists the
% temperature-dependent parameters concerned; they are reported only if the cell
% temperature actually departs from T_amb.
user_fields = {};
if nargin>3
    user_fields = fieldnames(varargin{1});
end
static_T = check_static_parameters(p,user_fields);

%% Define variables for simulation
if nargin>4
    p = fcn_system_vectors(p,init_cond,varargin{1});
else
    p = fcn_system_vectors(p,init_cond);
end
    
par_or.EMF = p.EMF; par_or.U_pos = p.U_pos_out; par_or.U_neg = p.U_neg_out;
par_or.dU_pos = p.dU_pos; par_or.dU_neg = p.dU_neg; 
par_or.cs_max_neg = p.cs_max_neg; par_or.cs_max_pos = p.cs_max_pos; 
m.dummy = 0; 
m = fcn_system_matrices(p,m,p.T_amb);

% Initial states. Variables suffixed with _prev/_prevt hold the states at the
% previous time step (k-1).
[cs_prevt, ce_prevt, phis_prev,T_prevt,Cl_prevt,Rf] = init(p,m,init_cond);
% If a temperature profile is provided as the third column of the input, the
% initial temperature is taken from it (with or without thermal dynamics),
% unless a struct init_cond specifies the initial states, including T.
if exist('F_temperature','var')==1 && not(isstruct(init_cond))
    T_prevt = F_temperature(0);
end
% Preallocate the output arrays (capped at max_prealloc_size columns)
max_prealloc_size = 2e8;
phis = zeros(p.nnp,min(max_prealloc_size,round(time_max/p.dt)));
phie = zeros(p.nx,min(max_prealloc_size,round(time_max/p.dt)));
if p.set_simp(6)
    cs = zeros(p.np*2+p.nn*2,min(max_prealloc_size,round(time_max/p.dt)));
else
    cs = zeros(p.np*p.nrp+p.nn*p.nrn,min(max_prealloc_size,round(time_max/p.dt)));
end
ce = zeros(p.nx,min(max_prealloc_size,round(time_max/p.dt)));
jn = zeros(p.nnp,min(max_prealloc_size,round(time_max/p.dt)));
eta = zeros(p.nnp,min(max_prealloc_size,round(time_max/p.dt)));
i0 = zeros(p.nnp,min(max_prealloc_size,round(time_max/p.dt)));
U = zeros(p.nnp,min(max_prealloc_size,round(time_max/p.dt)));
V = zeros(1,min(max_prealloc_size,round(time_max/p.dt)));
T = zeros(1,min(max_prealloc_size,round(time_max/p.dt)));
eta2 = zeros(p.nnp,min(max_prealloc_size,round(time_max/p.dt)));
eta_ox = zeros(p.nnp,min(max_prealloc_size,round(time_max/p.dt)));
jsei = zeros(p.nnp,min(max_prealloc_size,round(time_max/p.dt)));
jlpl = zeros(p.nnp,min(max_prealloc_size,round(time_max/p.dt)));
Fac = zeros(p.nnp,min(max_prealloc_size,round(time_max/p.dt)));
CeRat=zeros(p.nnp,min(max_prealloc_size,round(time_max/p.dt)));
FacT = zeros(p.nnp,min(max_prealloc_size,round(time_max/p.dt)));
j1 = zeros(p.nnp,min(max_prealloc_size,round(time_max/p.dt)));
j_ox = zeros(p.nnp,min(max_prealloc_size,round(time_max/p.dt)));
epse_neg_temp = zeros(p.nnp,min(max_prealloc_size,round(time_max/p.dt)));
epse_neg_temp(:,1) = p.epse_neg;
epss_pos_temp = zeros(p.nn,min(max_prealloc_size,round(time_max/p.dt)));
epss_pos_temp(:,1) = p.epss_pos;

scount=1;
if p.ageing
    se_init = [p.s100_neg; p.s100_pos; p.s0_neg; p.s0_pos]; 
    p.i0sei = p.i0seif(T_prevt); 
end
soc = compute_soc(cs_prevt,p); 
soc_prevt = soc; 
if soc <0 || soc>1+1e-3
    warning('Initial SOC = %d not in the range of [0,1]',soc)
end
p.k0 = p.k0f(T_prevt);

V(1) = phis_prev(end)-phis_prev(1);
T(1) = T_prevt; 
cs(:,1) = cs_prevt;
ce(:,1) = ce_prevt;
phis(:,1) = phis_prev;
Cl(1) = Cl_prevt; 
Rf_prevt = Rf; 
Closs_ox(1) = 0;
Closs_SEI(1) = 0;
Closs_LPL(1) = 0;

% Announce the start of the simulation
if p.verbose>0
    dispstat('Starting simulation...','keepthis','timestamp')
end

mem.dummy = 0;

% Memory variables (passed to, and returned by, a user-supplied input function)
mem.CycleNo = 1;  % Current cycle number (used for multi-cycle CC-CV charging)
mem.TotCycle = p.TotCycle;  % Total number of cycles for CC-CV charging
mem.Closs(1) = 0;
mem.Cbat_aged(1) = 0;
mem.CycleTimeStamp(1) = 0;
mem.Cbat_aged_current = p.Cbat;

warning_set = 0;
t_vec = 0; 
end_simulation = 0; 
solution_time = 0;
num_iter = 0; 
early_term_PE = 0;
max_iterations = 0;
dt_or = p.dt; 
%% Simulation
t= 1;
ic = 0; 
kl = 1;
kl2 = 0;
while not(end_simulation)
    % Time-stepping loop: one iteration per attempted time step
    tic()
    dt_prev = p.dt;
    if input_mode==2
        if nargout(input) == 4
            [i_app(t+1),mem,end_simulation,dt_user] = input(t,t_vec(t),i_app,V,soc,cs,ce,phis,phie,mem,p); 
            if dt_user>=dt_or
                dt_or = dt_user;
                p.dt = dt_or;
            end
            if dt_user<dt_or
                dt_or = dt_user;
                p.dt = dt_or;
               
           
            end
        elseif nargout(input)==3
            [i_app(t+1),mem,end_simulation] = input(t,t_vec(t),i_app,V,soc,cs,ce,phis,phie,mem,p);
        else
            error('input_current detected as a function handle, but does not have the required inputs and outputs defined.')
        end
    end
    
    % Time step selection
    if max_iterations
        % Newton's method did not converge at the previous attempt: use the reduced time step
        p.dt = dt_next;
    else
        % Otherwise use the nominal time step (shortened if needed to land on a multiple of dt_or)
        p.dt = dt_or-mod(t_vec(t),dt_or);
        if p.dt == 0
            p.dt = dt_or;
        end
    end
    
    % A vanishing time step means Newton's method did not converge, even with a very
    % small time step.
    if p.dt<1e-60
        warning('Algorithm did not converge at time %d after lowering the sampling time. Most likely, the model is being pushed into an infeasible region (Either cs>1 or ce<0). Try changing the input or parameters. Stopping simulation',t_vec(end))
        end_simulation =1;
    end
    t_vec(t+1) = t_vec(t)+p.dt; 
    if input_mode==0
        i_app(t+1) = input;
    end
    if input_mode==1
        i_app(t+1) = F_current(t_vec(t+1));
    end

    % Temperature used in the solve of this step (T_step):
    % - thermal dynamics: the temperature at the end of the previous step
    % - temperature profile (third column of input): profile value at t+1
    % - temperature set by the input function (mem.T_amb): that value
    % - otherwise: the constant ambient temperature p.T_amb
    if p.thermal_dynamics
        T_step = T_prevt;
    elseif exist('F_temperature','var')==1
        T_step = F_temperature(t_vec(t+1));
    elseif input_mode==2 && isfield(mem,'T_amb')
        T_step = mem.T_amb;
    else
        T_step = p.T_amb;
    end
    if not(isempty(static_T)) && abs(T_step-p.T_amb)>1
        if p.verbose>0
            warning('TOOFAB:staticTemperatureDependence', ['The cell temperature differs from T_amb. Temperature ' ...
                'dependence ignored for: %s (simplification 2 in set_simp keeps the value at T_amb). ' ...
                'Use 0 or 1 to follow the temperature.'], strjoin(static_T,', '))
        end
        static_T = {};
    end
    % Temperature-dependent kinetic parameters follow T_step in all modes
    p.k0 = p.k0f(T_step);
    if p.ageing
        p.i0sei = p.i0seif(T_step);
    end

    if(not(isequal(dt_prev,p.dt)))
        m = fcn_system_matrices(p,m,T_step);
    end

    m = fcn_system_matrices2(p,m,cs_prevt,ce_prevt,T_step);
    
    % Solve the set of algebraic equations (AEs) with Newton's method at time step t
    for k=1:p.iter_max
        % Evaluate the residual F_phis and the model states at the current iterate
        [F_phis,cs(:,t+1),ce(:,t+1),phie(:,t+1),jn(:,t+1),jsei(:,t+1),jlpl(:,t+1),i0(:,t+1),eta(:,t+1),eta2(:,t+1),eta_ox(:,t+1),j_ox(:,t+1),U(:,t+1),p,m,Fac(:,t+1),CeRat(:,t+1),j1_curr] = fcn_F(phis_prev,ce_prevt,cs_prevt,FacT(:,t),T_step,i_app(t+1),p,m);
        conv_check = norm(F_phis,2); 
        num_iter = num_iter+1; 
        % Iteration limit reached: flag non-convergence so that the step is retried with a
        % smaller time step
        if k==p.iter_max
            if not(max_iterations)
                ic = 0; 
            end
            warning_set = 1;
            max_iterations = 1;
            dt_inter = 0;
            ic = ic+1;
            end_simulation = 0;
            break
        end
        % Converged (or simulation ending): leave the Newton loop
        if(conv_check<p.tol ||end_simulation==1)
            max_iterations = 0;
            kl = 1;
            break
        end
        [J_phis,p] = fcn_J(cs(:,t+1),ce(:,t+1),FacT(:,t),CeRat(:,t),jn(:,t+1),j1_curr,i0(:,t+1),eta(:,t+1),eta2(:,t+1),eta_ox(:,t+1),T_step,p,m);
        
        if t==1
            phis_prev = real(phis_prev-(J_phis\F_phis)); 
        else
            phis_prev = real(phis_prev-(J_phis\F_phis)); 
        end
        
    end
    phis(:,t+1) = phis_prev; 
    
    V(t+1) = phis(end,t+1)+i_app(t+1)/p.A_surf*p.dx(end)*0.5/p.sigma_eff(end)...
        -phis(1,t+1)-i_app(t+1)/p.A_surf*p.dx(1)*0.5/p.sigma_eff(1)...
        +(p.R_cc/p.A_surf)*i_app(t+1);
    if mod(t,100)==0
        if p.verbose ==2
            print_loop(t_vec(end),time_max,i_app(t+1),V(t+1),k,solution_time, mem)
        end
    end
    
    if p.ageing   
        % Side reactions: SEI formation and lithium plating
 
        Closs_SEI(t+1) = Closs_SEI(t) + p.F*p.dt*p.dx_n*p.A_surf*(sum(abs(jsei(1:p.nn,t+1).*p.a_s(1:p.nn))));
        Closs_LPL(t+1) = Closs_LPL(t) - p.F*p.dt*p.dx_n*p.A_surf*(sum(jlpl(1:p.nn,t+1).*abs(p.a_s(1:p.nn))));
        FacT(1:p.nn,t+1)=FacT(1:p.nn,t)-(jlpl(1,t+1));
        Rf(:,t+1) = Rf_prevt-p.dt*(p.B1_s).*jsei(:,t+1)-p.dt*(p.B1_l).*jlpl(:,t+1); 

        idx_eps_pos = epse_neg_temp(:,t)>0;
        epse_neg_temp(:,t+1) = epse_neg_temp(:,t);
        epse_neg_temp(idx_eps_pos,t+1) = epse_neg_temp(idx_eps_pos,t) + p.dt*p.B2_s.*jsei(idx_eps_pos,t+1)+ p.dt*p.B2_l.*jlpl(idx_eps_pos,t+1);
        
        % Cathode oxidation
        epss_pos_temp(:,t+1) = epss_pos_temp(:,t) + p.dt*p.BO*j_ox(p.nn+1:end,t+1);
        Closs_ox(t+1) = Closs_ox(t) + p.F*p.dt*p.dx_p*p.A_surf*(sum(abs(j_ox(1+p.nn:end,t+1).*p.a_s(1+p.nn:end))));
        Cl(t+1) = Closs_SEI(t+1)+ Closs_LPL(t+1) +Closs_ox(t+1);
    else
        % FacT is read at every step, so it must also be propagated without ageing
        % (the number of steps can exceed round(time_max/dt), e.g., if dt does not
        % divide the final time).
        FacT(:,t+1) = FacT(:,t);
    end

    % Every 500 steps: update the stoichiometry windows, capacity and electrode
    % properties to the aged state
    if mod(t,500)==0 && p.ageing==1
        [Cbat_new,sbat] = fcn_Q(Cl(t+1),se_init,1,p); 
        p.s0_neg = sbat(3); p.s100_neg = sbat(1);
        p.s0_pos = sbat(4); p.s100_pos = sbat(2);
        stoichs{scount}.s0_neg= p.s0_neg;
        stoichs{scount}.s0_pos= p.s0_pos;
        stoichs{scount}.s100_neg= p.s100_neg;
        stoichs{scount}.s100_pos= p.s100_pos;
        scount=scount+1;
        se_init = sbat;
        Qs = soc_prevt*p.Cbat-(Cl(t+1)-Cl(t+1-500));
        p.Cbat = Cbat_new;
        soc_prevt = Qs/p.Cbat; 
        p.eps_e(1:p.nn) = epse_neg_temp(1:p.nn,t);
        mem.Cbat_aged_current = Cbat_new;
        
        p.epss_pos = epss_pos_temp(:,t);
        p.sigma_eff_pos = p.sigma_pos.*p.epss_pos;
        p.sigma_eff(p.nn+1:end) = p.sigma_eff_pos;
        p.a_s_pos = 3*p.epss_pos/p.R_pos; 
        p.a_s(p.nn+1:end) = p.a_s_pos;
        p.eps_s(p.nn+1:end) = p.epss_pos;
    end
    soc(t+1) = compute_soc(cs(:,t+1),p); 
    if p.set_simp(6)
        stoich = [cs(p.nn+p.np+1:p.nn+p.np+p.nn,t+1)/p.cs_max_neg; cs(2*p.nn+p.np+1:end,t+1)/p.cs_max_pos];
    else
        stoich = [cs(p.nrn:p.nrn:p.nrn*p.nn,t+1)/p.cs_max_neg; cs(p.nrn*p.nn+p.nrp:p.nrp:end,t+1)/p.cs_max_pos];
    end
    
    if p.thermal_dynamics
        T(t+1) = fcn_T(jn(:,t+1), U(:,t+1),stoich,V(t+1),i_app(t+1),T_step, p);
    else
        T(t+1) = T_step;
    end
    solution_time = solution_time+toc();
    % Termination conditions
    if (any(stoich>=1-1e-6) || any(stoich<=1e-6)) && not(max_iterations)
        end_simulation =1;
        warning('cs exceeeding either cs_max or is lower than 0. Stopping the simulation.')
        warning_set = 1;
    end
    if any(ce(:,t+1)<=1e-6) && not(max_iterations)
        end_simulation =1;
        warning_set = 1;
        warning('ce is lower than 0. Stopping the simulation.')
    end
    if (V(t+1) <p.Vmin || V(t+1) >p.Vmax) && not(max_iterations)
        % Voltage limits reached: stop the simulation without a warning
        end_simulation=1;
    end
    % Stop after repeated unsuccessful attempts to reduce the time step
    if kl>4 
        end_simulation = 1;
    end
    if t>5 &&(t_vec(t)-t_vec(t-5))<1e-4
        end_simulation = 1;
        early_term_PE = 1;
        warning('Simulation is not progressing. Stopping the simulation. Most likely causes are: too high applied current, ce close 0, cs close to cs_max or close to 0')
    end
    if end_simulation==1
        break
    end
    if t_vec(end)>=time_max
        break
    end
    
    % Prepare the next step: retry with a smaller time step if Newton did not converge,
    % otherwise accept the step
    if max_iterations
        dt_next = 0.5*p.dt; 
        % After repeated failures, reduce the time step drastically
        if ic>3
            dt_next = 1e-11*p.dt;
        end
        % Restart from the last accepted solution
        phis_prev = phis(:,t);
        kl = kl+1;
    else
        % Accept the step: store the states for the next step
        cs_prevt = cs(:,t+1); 
        ce_prevt = ce(:,t+1); 
        T_prevt = T(t+1); 
        soc_prevt = soc(t+1); 
        if p.ageing
            Cl_prevt = Cl(t+1);
            Rf_prevt = Rf(:,t+1);
            p.Rf = Rf_prevt;
        end
        t = t+1;
    end
end
out.sim_time = solution_time;
if warning_set==0
    if p.verbose>0
    dispstat(sprintf('Finished the simulation in %2.2f s \n',out.sim_time),'keepthis','timestamp');
    end
else
end
if warning_set ==1
    n_t = t+1;
else
    n_t = t+1; 
end
p.L = p.delta_neg+p.delta_sep+p.delta_pos; 
% If the simulation stalled, remove the last 5 non-progressing steps
if early_term_PE
    for i = 1:5
        t_vec(n_t-i) = [];
        cs(:,n_t-i) = [];
        ce(:,n_t-i) = [];
        phis(:,n_t-i) = [];
        phie(:,n_t-i) = [];
        jn(:,n_t-i) = [];
        U(:,n_t-i) = [];
        eta(:,n_t-i) = [];
        V(:,n_t-i) = [];
        i_app(:,n_t-i) = [];
        T(:,n_t-i) = [];
        soc(:,n_t-i) = [];
    end
    n_t = t_vec(end)+1;
end
% Store the outputs (column 1, the initial state, is excluded)
out.t = t_vec(2:n_t); 
out.cs = cs(:,2:n_t);
out.ce = ce(:,2:n_t); 
% NaN rows mark the separator, where solid-phase quantities are undefined
out.phis = [phis(1:p.nn,2:n_t); NaN(p.ns,n_t-1); phis(p.nn+1:end,2:n_t)]; 
out.phie = phie(:,2:n_t); 
if p.set_simp(6)
    out.cs_bar = [cs(p.nnp+(1:p.nn),2:n_t); NaN(p.ns,n_t-1); cs(p.nnp+(p.nn+1:p.nnp),2:n_t)];
else
    out.cs_bar = [cs(p.nrn:p.nrn:p.nrn*p.nn,2:n_t); NaN(p.ns,n_t-1); cs(p.nrn*p.nn+p.nrp:p.nrp:end,2:n_t)];
end
out.stoich = [out.cs_bar(1:p.nn,:)/p.cs_max_neg; NaN(p.ns,n_t-1); out.cs_bar(p.nns+1:end,:)/p.cs_max_pos]; 
out.jn = [jn(1:p.nn,2:n_t); NaN(p.ns,n_t-1); jn(p.nn+1:end,2:n_t)];  

out.U = [U(1:p.nn,2:n_t); NaN(p.ns,n_t-1); U(p.nn+1:end,2:n_t)];  
out.eta = [eta(1:p.nn,2:n_t); NaN(p.ns,n_t-1); eta(p.nn+1:end,2:n_t)]; 
out.V = V(2:n_t); 
out.i_app = i_app(2:n_t);
out.T = T(2:n_t); 
out.soc = soc(2:n_t);
out.param = par_or; 
out.mem = mem;


if p.ageing
    out.ageing.Cl_ox=Closs_ox(2:n_t);
    out.ageing.Closs_SEI=Closs_SEI(2:n_t);
    out.ageing.Closs_LPL=Closs_LPL(2:n_t);
    out.ageing.s0_neg_aged = sbat(3); 
    out.ageing.s100_neg_aged = sbat(1);
    out.ageing.s0_pos_aged = sbat(4);
    out.ageing.s100_pos_aged = sbat(2);
    out.ageing.Closs = Cl(2:n_t); 
    out.ageing.Rf = [Rf(1:p.nn,2:n_t); NaN(p.ns,n_t-1); Rf(p.nn+1:end,2:n_t)];
    out.ageing.jsei = [jsei(1:p.nn,2:n_t); NaN(p.ns,n_t-1); jsei(p.nn+1:end,2:n_t)]; 
    out.ageing.jlpl = [jlpl(1:p.nn,2:n_t); NaN(p.ns,n_t-1); jlpl(p.nn+1:end,2:n_t)]; 
    out.j_ox=j_ox(:,2:n_t);
    out.ageing.SEIFac= [Fac(1:p.nn,2:n_t); NaN(p.ns,n_t-1); Fac(p.nn+1:end,2:n_t)]; 
    out.ageing.eta2 = [eta2(1:p.nn,2:n_t); NaN(p.ns,n_t-1); eta2(p.nn+1:end,2:n_t)]; 
    out.ageing.eta_ox=eta_ox(:,2:n_t);
    out.states_end.Closs = Cl(n_t); 
    out.states_end.Rf = out.ageing.Rf(:,end); 
    out.ageing.epse_neg = [epse_neg_temp(1:p.nn,2:n_t); NaN(p.ns,n_t-1); epse_neg_temp(p.nn+1:end,2:n_t)];
    out.ageing.epss_pos = epss_pos_temp(:,2:n_t);
    out.ageing.LPLConc= FacT(:,2:n_t);
    out.stoichs=stoichs;
end

out.states_end.phis = phis(:,n_t);
out.states_end.cs = cs(:,n_t); 
out.states_end.ce = ce(:,n_t); 
if p.thermal_dynamics
    out.states_end.T = T(:,n_t); 
end

end
%% Functions
%-------------------------------------------------------------------------%
%-- Functions for the DFN model ------------------------------------------%
%-------------------------------------------------------------------------%
function soc = compute_soc(cs,p)
% Compute the state of charge from the volume-averaged solid-phase concentration in
% the negative electrode (trapezoidal integration over the particle radius).
if p.set_simp(6)==1
    % Reduced-order solid diffusion: the first nn states are already the volume-averaged
    % concentrations of the negative-electrode nodes
    cs_avg = mean(cs(1:p.nn));
else
    ri = 1:p.nrn;
    A_mean = (1/p.nn)*kron(ones(1,p.nn),eye(p.nrn));
    cs_avg_r = A_mean*cs(1:p.nn*p.nrn);
    cs_f = @(r)interp1([((ri-1)*p.dr_n)],cs_avg_r,r,'linear','extrap');

    n_int = 100;
    r_neg = linspace(0,p.R_neg,n_int);
    dr_n = r_neg(2)-r_neg(1);
    fx_kp1 = diag(r_neg(2:end).^2)*cs_f(r_neg(2:end))';
    fx_k = diag(r_neg(1:end-1).^2)*cs_f(r_neg(1:end-1))';
    cs_avg = sum(3/p.R_neg^3*(fx_kp1+fx_k)/2*dr_n);
end
soc = (cs_avg/p.cs_max_neg-p.s0_neg)/(p.s100_neg-p.s0_neg);
end

function [ F_phis,cs,ce,phie,jn,jsei,jlpl,i0,eta,eta2,eta_ox,j_ox,U,p,m,Fac,CeRat,j1] = fcn_F(phis,ce_prevt,cs_prevt,FacLPL,T,i_app,p,m)
%-------------------------------------------------------------------------%
%- Compute the residual F_phis and the states that depend on phis. -------%
%-------------------------------------------------------------------------% 
jn = -m.Bphis_inv*(m.Aphis*phis+m.Cphis*i_app);
ce =  m.Gamma_ce*i_app+m.Phi_ce*phis+m.Theta_ce; 
phie = m.Gamma_phie*i_app+m.Phi_phie*phis+m.Pi_phie*log(ce); 
phie_bar = m.Aphie_bar*phie; 

if p.ageing
    % The definition of eta2 depends on where the ageing side reactions are
    % assumed to take place. Our assumption is based on the outcomes of
    % [le Roux et al., JPS 2026]. An alternative definition that includes the
    % film resistance:
    % eta2 = phis-phie_bar-p.Rf.*p.F.*jn;
    eta2 = phis-phie_bar;
    if p.ageingMech.SEI && p.ageingMech.LimitedSEI
        Fac=exp(-p.Rf*(p.lamda_sei));
        jsei = Fac.*(p.i0sei/p.F).*(-(exp(-p.ac_sei*p.F/(p.R*T)*eta2)));
    elseif p.ageingMech.SEI && ~ p.ageingMech.LimitedSEI
        Fac=zeros(p.np+p.nn,1);
        jsei = (p.i0sei/p.F).*(-(exp(-p.ac_sei*p.F/(p.R*T)*eta2)));
    else 
        jsei = zeros(p.nn+p.np,1); 
        Fac=zeros(p.nn+p.np,1);
       
    end
    if p.ageingMech.LPL

            if ~(exist('jlpl',"var"))
                jlpl=zeros(20,1);
            end

            CeRat=[ce_prevt(1:10);ce_prevt(21:30)];
            jlpl = (p.i0lpl/p.F).*(((FacLPL/1000).*exp((1-p.ac_lpl)*p.F/(p.R*T)*eta2))-((CeRat/1000).*exp(-p.ac_lpl*p.F/(p.R*T).*eta2)));
           
            jlpl(p.nn+1:end) = zeros(p.np,1); 
        
    else
        jlpl = zeros(p.nn+p.np,1); 
        CeRat=zeros(p.nn+p.np,1);
    end
    if p.ageingMech.Oxidation
        eta_ox = phis-phie_bar;
        j_ox = (p.i0ox/p.F).*exp(p.aa_ox*p.F/(p.R*T)*eta_ox);
    else 
        j_ox = zeros(p.nn+p.np,1);
        eta_ox = zeros(p.nn+p.np,1);
    end
    jsei(p.nn+1:end) = zeros(p.np,1); 
   
    Fac(p.nn+1:end)=zeros(p.np,1);
   
    j_ox(1:p.nn,:) = zeros(p.nn,1);
    eta_ox(1:p.nn,:) = zeros(p.nn,1); 
else
    jsei = zeros(p.nn+p.np,1); 
    jlpl = zeros(p.nn+p.np,1); 
    Fac=zeros(p.nn+p.np,1);
    eta2 = zeros(p.nn+p.np,1);
    j_ox = zeros(p.nn+p.np,1);
    eta_ox = zeros(p.nn+p.np,1);
    CeRat=zeros(p.nn+p.np,1);
end
j1 = jn-jsei-jlpl-j_ox; 
if p.set_simp(6)==1
    cs = -m.Acs_hat_inv*(m.Bcs_hat*j1+[cs_prevt(1:p.nnp);zeros(p.nnp,1)]); 
else
    cs = -m.Acs_hat_inv*(m.Bcs_hat*j1+cs_prevt); 
end
ce_bar = m.Ace_bar*ce; 
cs_bar = m.Acs_bar*cs; 

if p.set_simp(2)==0
    m = De_matrices(ce,T,p,m);
    m.Theta_ce = -m.Ace_hat_inv*ce_prevt; 
    m.Theta_ce_bar = m.Ace_bar*m.Theta_ce;
end

if p.set_simp(4)==0
    m = Ds_matrices(cs_bar(1:p.nn)/p.cs_max_neg,cs_bar(p.nn+1:end)/p.cs_max_pos,T,p,m); 
    if p.set_simp(6)
        m.Theta_cs = -m.Acs_hat_inv*[cs_prevt(1:p.nnp);zeros(p.nnp,1)]; 
    else
        m.Theta_cs = -m.Acs_hat_inv*cs_prevt; 
    end
    m.Theta_cs_bar = m.Acs_bar*m.Theta_cs; 
end

if p.set_simp(1)==0
    m = kappa_matrices(ce,T,p,m);
    m = nu_matrices(ce,T,p,m);
elseif p.set_simp(3)==0
    m = nu_matrices(ce,T,p,m);
end

i0 = p.k0.*ce_bar.^p.alpha_a.*(p.cs_bar_max-cs_bar).^p.alpha_a.*cs_bar.^p.alpha_c; 


if not(isreal(i0))
    p.warning_i0 = 1;
end

w = cs_bar(1:p.nn)/p.cs_max_neg; 
z = cs_bar(p.nn+1:end)/p.cs_max_pos; 

if not(isreal(w)) || not(isreal(z))
    w = 0.5*ones(p.nn,1); 
    z = 0.5*ones(p.np,1); 
end

U = [p.U_neg(w); p.U_pos(z)]; 
eta = phis-phie_bar-U-p.F*p.Rf.*jn;


if p.set_simp(5)==1 
    F_phis = p.F*j1./i0-(p.alpha_a+p.alpha_c)*p.F/(p.R*T)*eta;
else
    exp1 = exp(p.alpha_a*p.F*eta/(p.R*T)); 
    exp2 = exp(-p.alpha_c*p.F*eta/(p.R*T)); 
    F_phis = p.F*jn./i0-(exp1-exp2);
end

if not(isreal(F_phis))
    p.warning_i0 = 1;
end

end

function [J_phis,p] = fcn_J(cs,ce,FacLPL,CeRat,jn,j1,i0,eta,eta2,eta_ox,T,p,m)
%-------------------------------------------------------------------------%
%- Compute the Jacobian J_phis of F_phis with respect to phis. -----------%
%-------------------------------------------------------------------------% 

% Exchange current density and its derivatives, Eq. (7) in Xia et al. (2017)

cs_bar = m.Acs_bar*cs; 
ce_bar = m.Ace_bar*ce; 
di0dcs = (-p.alpha_a./(p.cs_bar_max-cs_bar)+p.alpha_c./cs_bar).*i0; 
di0dce = p.alpha_a./ce_bar.*i0; 
djndphis = -m.Bphis_inv*m.Aphis; 

dphiedphis = m.Phi_phie_bar+m.Pi_phie_bar*diag(1./ce)*m.Phi_ce;  

if p.ageing
    % As in fcn_F, eta2 excludes the film resistance. An alternative definition that
    % includes it:
    % deta2dphis = eye(p.nnp)-dphiedphis-diag(p.F*p.Rf)*djndphis;
    deta2dphis = eye(p.nnp)-dphiedphis;
    % SEI formation
    
    if p.ageingMech.LimitedSEI
        djseidphis = diag(exp(-p.Rf.*p.lamda_sei).*p.i0sei).*(p.ac_sei/(p.R*T).*(exp(-p.ac_sei*p.F/(p.R*T)*eta2)))*deta2dphis;
    else
        djseidphis = diag(p.i0sei*(p.ac_sei/(p.R*T)*(exp(-p.ac_sei*p.F/(p.R*T)*eta2))))*deta2dphis; 
    end
    djseidphis(p.nn+1:end,:) = zeros(p.np,p.nnp); 
    
    % Lithium plating
    lpl_exp1 = exp((1-p.ac_lpl)*p.F*eta/(p.R*T)); 
    lpl_exp2 = exp(-p.ac_lpl*p.F*eta/(p.R*T)); 
    dexp1dphislpl = diag((FacLPL/1000)*p.i0lpl*(1-p.ac_lpl)/(p.R*T).*lpl_exp1)*deta2dphis; 
    dexp2dphislpl = -diag((CeRat/1000)*p.i0lpl*p.ac_lpl/(p.R*T).*lpl_exp2)*deta2dphis; 
    djlpldphis = dexp1dphislpl-dexp2dphislpl; 

    djlpldphis(p.nn+1:end,:) = zeros(p.np,p.nnp); 

    % Cathode oxidation
    deta_oxdphis = eye(p.nnp)-dphiedphis;
    dj_oxdphis = diag(p.i0ox*p.aa_ox/(p.R*T)*exp(p.aa_ox*p.F/(p.R*T)*eta_ox))*deta_oxdphis;
   
    dj_oxdphis(1:p.nn,:) = zeros(p.nn,p.nnp);
    
    % Total derivative of j1 with respect to phis, including the side reactions
    dj1dphis = djndphis-djseidphis-djlpldphis-dj_oxdphis;
else
    dj1dphis = djndphis; 
    
end

if p.ageing
    dcsdphis = -m.Acs_j1*dj1dphis;
else
    dcsdphis = m.Phi_cs_bar; 
end
dcedphis = m.Phi_ce_bar; 

di0dphis = diag(di0dcs)*dcsdphis+diag(di0dce)*dcedphis; 

w = cs_bar(1:p.nn)/p.cs_max_neg; 
z = cs_bar(p.nn+1:end)/p.cs_max_pos;

if not(isreal(w)) || not(isreal(z)) || any(isnan(w)) || any(isnan(z))
    w = 0.5*ones(p.nn,1); 
    z = 0.5*ones(p.np,1); 
end

dUdcs = diag([p.dU_neg(w)/p.cs_max_neg; p.dU_pos(z)/p.cs_max_pos]); 
dUdphis = dUdcs*dcsdphis; 

detadphis = eye(p.nnp)-dphiedphis-dUdphis-diag(p.F*p.Rf)*djndphis; 

if p.set_simp(5)==1 
    J_phis = p.F*diag(1./i0)*dj1dphis-p.F*diag(j1./i0.^2)*di0dphis-(p.alpha_a+p.alpha_c)*p.F/(p.R*T)*detadphis; 
else
    exp1 = exp(p.alpha_a*p.F*eta/(p.R*T)); 
    exp2 = exp(-p.alpha_c*p.F*eta/(p.R*T)); 
    dexp1dphis = diag(p.alpha_a*p.F/(p.R*T)*exp1)*detadphis; 
    dexp2dphis = -diag(p.alpha_c*p.F/(p.R*T)*exp2)*detadphis; 
    J_phis = p.F*diag(1./i0)*djndphis-p.F*diag(jn./i0.^2)*di0dphis-(dexp1dphis-dexp2dphis); 
end
end

function [T] = fcn_T(jn, U,stoich,V,i_app,T_prevt, p)
% Lumped thermal model: explicit Euler update of the cell temperature.
qconvec = p.hc*(p.T_amb-T_prevt); 
DeltaT = U-T_prevt*[p.dU_dT_neg(stoich(1:p.nn)); p.dU_dT_pos(stoich(p.nn+1:end))] ; 
% Resistive and reversible heat generation. Only the heat of mixing due to
% non-uniform current distribution is accounted for.
qchem = i_app*V-p.A_surf*p.F*ones(1,p.nnp)*(p.dx(p.elec_range).*p.a_s.*jn.*DeltaT);
T = T_prevt+p.dt/(p.Cp*p.m)*(qconvec+qchem);  % Energy balance: m*Cp*dT/dt = heat flow [W]
end

function [ cs, ce, phis,T,Closs,Rf] = init(p,m,init_cond)
%-------------------------------------------------------------------------%
%- Initial conditions for the states cs, ce, phis, T, Closs and Rf. ------%
%-------------------------------------------------------------------------%
if isstruct(init_cond)
    if not(isfield(init_cond,'cs')) || not(isfield(init_cond,'ce'))
        error('Initial condition for cs and ce are not specified in init_cond')
    else
        cs = init_cond.cs; 
        ce = init_cond.ce;
    end
    if p.thermal_dynamics
        if not(isfield(init_cond,'T'))
            error('Temperature dynamics are enabled, but initial condition for T is not specified in init_cond')
        else
            T = init_cond.T;
        end
    else
        T = p.T_amb;
    end
    phis = init_cond.phis;
    if p.ageing
        if not(isfield(init_cond,'Closs'))
            error('Ageing is enabled, but initial condition for Closs is not specified in init_cond')
        else
            Closs = init_cond.Closs;
        end
        if not(isfield(init_cond,'Rf'))
            error('Ageing is enabled, but initial condition for Rf is not specified in init_cond')
        else
            Rf = init_cond.Rf(p.elec_range);
        end
    else
        Closs = 0;
        Rf = p.Rf; 
    end
    
else
    cs0_neg = p.s0_neg*p.cs_max_neg;
    cs100_neg = p.s100_neg*p.cs_max_neg;
    cs0_pos = p.s0_pos*p.cs_max_pos;
    cs100_pos = p.s100_pos*p.cs_max_pos;

    % init_cond(1) is either an initial SOC or, if larger than 2, an initial voltage [V],
    % which is converted to an SOC through the EMF curve.
    if init_cond(1) >2
        x = linspace(0,1,10000); 
        EMF = p.U_pos((p.s100_pos-p.s0_pos)*x+p.s0_pos)-p.U_neg((p.s100_neg-p.s0_neg)*x+p.s0_neg); 
        soc_init = interp1(EMF,x,init_cond(1),'linear','extrap'); 
    else
        soc_init = init_cond(1);
    end

    if p.set_simp(6)
        cs(1:p.nn) = (cs100_neg-cs0_neg)*soc_init+cs0_neg; 
        cs(p.nn+1:p.nnp) = (cs100_pos-cs0_pos)*soc_init+cs0_pos; 
        cs(p.nnp+1:p.nnp+p.nn) = (cs100_neg-cs0_neg)*soc_init+cs0_neg; 
        cs(p.nnp+p.nn+1:2*p.nnp) = (cs100_pos-cs0_pos)*soc_init+cs0_pos; 
        cs = cs'; 
        cs_bar= m.Acs_bar*cs;
    else

    cs(1:p.nn*p.nrn,1) = (cs100_neg-cs0_neg)*soc_init+cs0_neg;
    cs(p.nn*p.nrn+1:p.nn*p.nrn+p.np*p.nrp,1) = (cs100_pos-cs0_pos)*soc_init+cs0_pos; 
    cs_bar= [cs(p.nrn:p.nrn:p.nrn*p.nn); cs(p.nrn*p.nn+p.nrp:p.nrp:end)];
    end

    ce(:,1) = p.ce0*ones(p.nx,1);

    w = cs_bar(1:p.nn)/p.cs_max_neg; 
    z = cs_bar(p.nn+1:end)/p.cs_max_pos; 
    phis = [p.U_neg(w); p.U_pos(z)]; 

    T = p.T_amb;
    % With ageing, init_cond(2) specifies the initial capacity, from which the capacity
    % loss and film resistance are derived.
    if length(init_cond)>1
        se_init = [p.s100_neg; p.s100_pos; p.s0_neg; p.s0_pos]; 
        Closs = fcn_Q_inv(init_cond(2),se_init,0,p);
        jsei_avg_tot = Closs/(p.F*p.dt*p.dx_n*p.A_surf*p.a_s_neg*p.nn); 
        Rf = p.Rf+(p.dt*p.B1_s.*jsei_avg_tot)*[ones(p.nn,1); zeros(p.np,1)]; 
    else
        Closs = p.Closs_init;
        Rf = p.Rf; 
    end
    
end
end

function [Q, stoich_Q] = fcn_Q(Closs,stoich_Q_prev,indicator,p)
% Solve for the electrode stoichiometry limits [s100_neg; s100_pos; s0_neg; s0_pos]
% and the cell capacity Q for a given capacity loss Closs, using Newton's method.
% With indicator = 0, large losses are approached in steps of 1000 C to aid convergence.
x_prev = stoich_Q_prev; 
gamma_neg = mean(p.epss_neg)*p.delta_neg*p.cs_max_neg*p.A_surf*p.F; 
gamma_pos = mean(p.epss_pos)*p.delta_pos*p.cs_max_pos*p.A_surf*p.F;
Q0 = p.s100_neg_fresh*gamma_neg+p.s100_pos_fresh*gamma_pos; 
k = 1; 

if Closs<=1000 || indicator
    n_parts = 1;
else
    n_parts = ceil(Closs/1000);
end
Closs_orig = Closs; 
for i = 1:n_parts
    Closs = 1000*i; 
    if i==n_parts
        Closs = Closs_orig;
    end
while(1)
    F = [x_prev(1)*gamma_neg+x_prev(2)*gamma_pos-(Q0-Closs);...
        p.U_pos(x_prev(2))-p.U_neg(x_prev(1))-p.OCV_max;...
        x_prev(3)*gamma_neg+x_prev(4)*gamma_pos-(Q0-Closs);...
        p.U_pos(x_prev(4))-p.U_neg(x_prev(3))-p.OCV_min]; 
    J = [gamma_neg gamma_pos 0 0; -p.dU_neg(x_prev(1)) p.dU_pos(x_prev(2)) 0 0; ...
        0 0 gamma_neg gamma_pos;0 0 -p.dU_neg(x_prev(3)) p.dU_pos(x_prev(4))]; 
    x = x_prev-(J\F);
    if norm(x-x_prev,2)<1e-10
        break
    end
    x_prev= x;
    k = k+1; 
    if k>1000
        break
    end
end
end
stoich_Q = x; 
Q = (stoich_Q(1)-stoich_Q(3))*p.epss_neg*p.delta_neg*p.A_surf*p.cs_max_neg*p.F; 
end

function [Closs] = fcn_Q_inv(Q,stoich_Q_prev,indicator,p)
% Inverse of fcn_Q: solve for the capacity loss Closs (and the stoichiometry limits)
% for a given cell capacity Q, using Newton's method. With indicator = 0, the capacity
% is approached in steps of 500 C to aid convergence.
x_prev = [stoich_Q_prev; 0];  
gamma_neg = mean(p.epss_neg)*p.delta_neg*p.cs_max_neg*p.A_surf*p.F; 
gamma_pos = mean(p.epss_pos)*p.delta_pos*p.cs_max_pos*p.A_surf*p.F;
Q0 = p.s100_neg_fresh*gamma_neg+p.s100_pos_fresh*gamma_pos; 
k = 1; 

if p.Cbat-Q<=500 || indicator
    n_parts = 1;
else
    n_parts = ceil((p.Cbat-Q)/500);
end
Q_orig = Q; 
for i = 1:n_parts
    Q = p.Cbat-500*i; 
    if i==n_parts
        Q = Q_orig;
    end
    x_prev = [x_prev(1:4); Q];  
while(1)
    F = [x_prev(1)*gamma_neg+x_prev(2)*gamma_pos-(Q0-x_prev(5));...
        p.U_pos(x_prev(2))-p.U_neg(x_prev(1))-p.OCV_max;...
        x_prev(3)*gamma_neg+x_prev(4)*gamma_pos-(Q0-x_prev(5));...
        p.U_pos(x_prev(4))-p.U_neg(x_prev(3))-p.OCV_min;...
        Q-(x_prev(1)-x_prev(3))*p.epss_neg*p.delta_neg*p.A_surf*p.cs_max_neg*p.F]; 
    J = [gamma_neg gamma_pos 0 0 1; -p.dU_neg(x_prev(1)) p.dU_pos(x_prev(2)) 0 0 0; ...
        0 0 gamma_neg gamma_pos 1;0 0 -p.dU_neg(x_prev(3)) p.dU_pos(x_prev(4)) 0;...
        -p.epss_neg*p.delta_neg*p.A_surf*p.cs_max_neg*p.F 0 p.epss_neg*p.delta_neg*p.A_surf*p.cs_max_neg*p.F 0 0]; 
    x = x_prev-(J\F);
    if norm(x-x_prev,2)<1e-10
        break
    end
    x_prev= x;
    k = k+1; 
    if k>1000
        break
    end
end
end
Closs = x_prev(5); 
end

function [ m ] = fcn_system_matrices(p,m,T)
%-------------------------------------------------------------------------%
%- Defines the system matrices that do not change in the time-stepping ---%
%- loop. The matrices that do change are built in their own functions. ---%
%-------------------------------------------------------------------------%
% Stoichiometries in the middle of the windows, used where a stoichiometry-dependent
% Ds is needed before the states are taken into account
stoich_mid_neg = (p.s0_neg+p.s100_neg)/2;
stoich_mid_pos = (p.s0_pos+p.s100_pos)/2;
if p.set_simp(6)
    m.Acs_hat = [-eye(p.nnp) zeros(p.nnp); -eye(p.nnp) eye(p.nnp)];
    m.Acs_hat_inv = inv(m.Acs_hat); 
else
Acs_jn = sparse(fcn_Acs_j(p.nrn));
m.Acs_jp = sparse(fcn_Acs_j(p.nrp));
if isa(p.Ds_neg,'function_handle') 

    if nargin(p.Ds_neg)>1
        Acs_n = sparse(kron(eye(p.nn),Acs_jn)*diag((1/p.dr_n^2)*p.Ds_neg(stoich_mid_neg,p.T_amb)*ones(p.nn,1)'*kron(eye(p.nn), ones(1,p.nrn))));
    else
        Acs_n = sparse(kron(eye(p.nn),Acs_jn)*diag((1/p.dr_n^2)*p.Ds_neg(p.T_amb)*ones(p.nn,1)'*kron(eye(p.nn), ones(1,p.nrn))));
    end

else 
    Acs_n = sparse(kron(eye(p.nn),Acs_jn)*diag((1/p.dr_n^2)*p.Ds_neg*ones(p.nn,1)'*kron(eye(p.nn), ones(1,p.nrn))));
end
m.Acs_hat_n = p.dt*Acs_n-speye(p.nrn*p.nn);
m.Acs_hat_inv_n = inv(m.Acs_hat_n);
% Temperature at which the negative-electrode Ds block was last built in
% Ds_matrices (NaN: not built yet)
m.Dsn_T = NaN;

Bcs_jn = -2*(p.dr_n+p.R_neg)/(p.dr_n*p.R_neg)*[zeros(p.nrn-1,1); 1];
Bcs_jp = -2*(p.dr_p+p.R_pos)/(p.dr_p*p.R_pos)*[zeros(p.nrp-1,1); 1];
Bcs_n = sparse(kron(eye(p.nn), Bcs_jn));
Bcs_p = sparse(kron(eye(p.np), Bcs_jp));
Bcs = blkdiag(Bcs_n,Bcs_p);
m.Bcs_hat = Bcs*p.dt; 
end

Bce = (diag(p.a_s.*(1-p.t_plus)./(p.eps_e(p.elec_range)))); 
Bce = sparse([Bce(1:p.nn,:); zeros(p.ns,p.nnp); Bce(p.nn+1:end,:)]);
m.Bce_hat = p.dt*Bce; 

Aphis_neg = fcn_Aw(p.sigma_eff(1:p.nn),ones(p.nn,1),p.dx(1:p.nn),p);
Aphis_pos = fcn_Aw(p.sigma_eff(p.nn+1:end),ones(p.np,1),p.dx(p.nns+1:end),p);
m.Aphis = sparse(blkdiag(Aphis_neg, Aphis_pos)); 

Bphis = sparse(diag(-p.a_s*p.F.*p.dx(p.elec_range))); 
m.Cphis = sparse([-1/p.A_surf; zeros(p.nnp-2,1); 1/p.A_surf]); 

m.Bphie = (diag(p.a_s*p.F.*p.dx(p.elec_range))); 
m.Bphie = sparse([m.Bphie(1:p.nn,:); zeros(p.ns,p.nnp); m.Bphie(p.nn+1:end,:)]);
m.Bphie(end) = 0; 

if p.set_simp(6)
    m.Acs_bar = [zeros(p.nnp) eye(p.nnp)]; 
else
Acs_temp_n = kron(eye(p.nn),[zeros(1,p.nrn-1) 1]); 
Acs_temp_p = kron(eye(p.np),[zeros(1,p.nrp-1) 1]);
m.Acs_bar = sparse(blkdiag(Acs_temp_n,Acs_temp_p)); 
end
Ace_temp = blkdiag(eye(p.nn), zeros(p.ns), eye(p.np)); 
m.Ace_bar = sparse([Ace_temp(1:p.nn,:); Ace_temp(p.nns+1:end,:)]); 
m.Aphie_bar = m.Ace_bar;

m.Bphis_inv = inv(Bphis); 

% Parameters with simplification 2 are static and are evaluated at T_amb,
% independent of the temperature at which the matrices are (re)built.
% Simplification 0 is re-evaluated at the current temperature in fcn_F.
if p.set_simp(2)==2
    m = De_matrices(p.ce0,p.T_amb,p,m);
elseif p.set_simp(2)==0
    m = De_matrices(p.ce0,T,p,m);
end

if p.set_simp(4)==2
    m = Ds_matrices(stoich_mid_neg*ones(p.nn,1),stoich_mid_pos*ones(p.np,1),p.T_amb,p,m);
elseif p.set_simp(4)==0
    m = Ds_matrices(stoich_mid_neg*ones(p.nn,1),stoich_mid_pos*ones(p.np,1),T,p,m);
end

if p.set_simp(1)==2
    m = kappa_matrices(p.ce0,p.T_amb,p,m);
    m = nu_matrices(p.ce0,p.T_amb,p,m);
    % Temperature at which the static diffusion-potential matrix was last built
    m.nu_T = p.T_amb;
elseif p.set_simp(1)==0
    m = kappa_matrices(p.ce0,T,p,m);
    m = nu_matrices(p.ce0,T,p,m);
end
end

function [ m ] = fcn_system_matrices2( p, m,cs_prevt, ce_prevt,T)
%-------------------------------------------------------------------------%
%- Updates the matrices that depend on the previous states and on --------%
%- the temperature. Called at every time step. ---------------------------%
%-------------------------------------------------------------------------%
if p.set_simp(2)==1
    m = De_matrices(ce_prevt,T,p,m); 
end

if p.set_simp(4)==1
    cs_bar = m.Acs_bar*cs_prevt; 
    m = Ds_matrices(cs_bar(1:p.nn)/p.cs_max_neg,cs_bar(p.nn+1:end)/p.cs_max_pos,T,p,m);
end


if p.set_simp(1)==1
    m = kappa_matrices(ce_prevt,T,p,m); 
    m = nu_matrices(ce_prevt,T,p,m); 
elseif p.set_simp(3)==1 && not(p.set_simp(1)==0)
    m = nu_matrices(ce_prevt,T,p,m);
elseif p.set_simp(1)==2 && p.set_simp(3)==2 && T~=m.nu_T
    % kappa and dlnfdce are static, but the diffusion-potential coefficient nu is
    % also explicitly proportional to the temperature
    m = nu_matrices(p.ce0,T,p,m);
    m.nu_T = T;
end

if p.set_simp(4)==1 || p.set_simp(4)==2 || p.set_simp(4)==0
    if p.set_simp(6)==1
        m.Theta_cs = -m.Acs_hat_inv*[cs_prevt(1:p.nnp);zeros(p.nnp,1)]; 
    else
    m.Theta_cs = -m.Acs_hat_inv*cs_prevt; 
    end
    m.Theta_cs_bar = m.Acs_bar*m.Theta_cs; 
end
if p.set_simp(2)==1 || p.set_simp(2)==2 || p.set_simp(2)==0
    m.Theta_ce = -m.Ace_hat_inv*ce_prevt; 
    m.Theta_ce_bar = m.Ace_bar*m.Theta_ce;
end
end 

function m = De_matrices(ce,T,p,m)
    if nargin(p.De_eff)>1
        m.Ace = sparse(fcn_Aw(p.De_eff(ce,T),p.eps_e.*p.dx,p.dx,p));
    else
        m.Ace = sparse(fcn_Aw(p.De_eff(T),p.eps_e.*p.dx,p.dx,p));
    end
    m.Ace_hat = (p.dt*m.Ace-speye(p.nx)); 
    m.Ace_hat_inv = inv(m.Ace_hat);
    prem2 = m.Ace_hat_inv*(m.Bce_hat*m.Bphis_inv); 
    m.Gamma_ce = prem2*m.Cphis;
    m.Phi_ce = prem2*m.Aphis;
    m.Gamma_ce_bar = m.Ace_bar*m.Gamma_ce;
    m.Phi_ce_bar = m.Ace_bar*m.Phi_ce; 
end

function m = Ds_matrices(stoichn,stoichp,T,p,m)
    if p.set_simp(6)
        % Ds_neg and Ds_pos may each depend on T only, or on stoichiometry and T
        if nargin(p.Ds_neg)>1
            Ds_n = p.Ds_neg(stoichn,T);
        else
            Ds_n = p.Ds_neg(T);
        end
        if nargin(p.Ds_pos)>1
            Ds_p = p.Ds_pos(stoichp,T);
        else
            Ds_p = p.Ds_pos(T);
        end
        p.Ds = [ones(p.nn,1).*Ds_n; ones(p.np,1).*Ds_p];
        m.Bcs_hat = [-diag(3*p.dt./p.Rs); diag(p.Rs./(5*p.Ds))]; 
    else
        %The negative electrode block is built in fcn_system_matrices at T_amb.
        %Unless Ds is static (simplification 2), rebuild it when the temperature
        %(or stoichiometry dependence) requires it.
        if p.set_simp(4)~=2 && (isnan(m.Dsn_T) || m.Dsn_T~=T || nargin(p.Ds_neg)>1)
            Acs_jn = sparse(fcn_Acs_j(p.nrn));
            if nargin(p.Ds_neg)>1
                Ds_n = p.Ds_neg(stoichn,T);
            else
                Ds_n = p.Ds_neg(T);
            end
            Acs_n = kron(speye(p.nn),Acs_jn)*diag(((1/p.dr_n^2)*(ones(p.nn,1).*Ds_n)'*kron(speye(p.nn), ones(1,p.nrn))));
            m.Acs_hat_inv_n = inv(p.dt*Acs_n-speye(p.nrn*p.nn));
            m.Dsn_T = T;
        end
        if nargin(p.Ds_pos)>1
            Acs_p = kron(speye(p.np),m.Acs_jp)*diag(((1/p.dr_p^2)*(ones(p.np,1).*p.Ds_pos(stoichp,T))'*kron(speye(p.np), ones(1,p.nrp))));
        else
            Acs_p = kron(speye(p.np),m.Acs_jp)*diag(((1/p.dr_p^2)*(ones(p.np,1).*p.Ds_pos(T))'*kron(speye(p.np), ones(1,p.nrp))));
        end
        Acs_hat_p = p.dt*Acs_p-speye(p.nrp*p.np);
        Acs_hat_inv_p = inv(Acs_hat_p); 
        m.Acs_hat_inv = blkdiag(m.Acs_hat_inv_n,Acs_hat_inv_p);  
    end
    prem1 = m.Acs_hat_inv*(m.Bcs_hat*m.Bphis_inv); 
    m.Gamma_cs = prem1*m.Cphis;
    m.Phi_cs = prem1*m.Aphis;
    m.Gamma_cs_bar = m.Acs_bar*m.Gamma_cs;
    m.Phi_cs_bar = m.Acs_bar*m.Phi_cs; 
    m.Acs_j1 = m.Acs_bar*m.Acs_hat_inv*m.Bcs_hat; 
end

function m = kappa_matrices(ce,T,p,m)
    Aphie = (fcn_Aw(p.kappa_eff(ce,T),ones(p.nx,1),p.dx,p));
    Aphie(end,end-1:end) = [0 1]; 
    m.Aphie_inv = inv(Aphie); 
    prem4 = m.Aphie_inv*(m.Bphie*m.Bphis_inv); 
    m.Gamma_phie = prem4*m.Cphis;
    m.Phi_phie= prem4*m.Aphis;
    m.Gamma_phie_bar = m.Aphie_bar*m.Gamma_phie;
    m.Phi_phie_bar = m.Aphie_bar*m.Phi_phie; 
end

function m = nu_matrices(ce,T,p,m)
    Dphie = fcn_Aw(p.nu(ce,T),ones(p.nx,1),p.dx,p);
    Dphie(end,end-1:end) = [0 0]; 
    m.Pi_phie= -m.Aphie_inv*Dphie; 
    m.Pi_phie_bar = m.Aphie_bar*m.Pi_phie; 
    
end

function [ Acs_j ] = fcn_Acs_j(nr )
% Finite-difference matrix of the radial diffusion operator in a spherical particle
% (nr nodes).
temp1 = linspace(0,nr-2,nr-1)./linspace(1,nr-1,nr-1);
temp2 = [2 linspace(2,nr-1,nr-2)./linspace(1,nr-2,nr-2)];

temp3 = diag(temp1,-1)-2*eye(nr)+diag(temp2,1);
temp3(nr,nr-1) = 2;
Acs_j = temp3;
end
function [ Aw] = fcn_Aw(alpha1, alpha0, dx,p)
% Finite-volume matrix of a diffusion-type operator with zero-flux boundaries. The
% face values of alpha1 follow p.fvm_method, and alpha0 scales each row.
switch p.fvm_method
    case 1  % Harmonic mean
        alpha1_face= alpha1(2:end).*alpha1(1:end-1).*(dx(2:end)+dx(1:end-1))./(alpha1(2:end).*dx(1:end-1)+alpha1(1:end-1).*dx(2:end)); 
    case 2  % Linear variation
        alpha1_face = (alpha1(2:end).*dx(1:end-1)+alpha1(1:end-1).*dx(2:end))./(dx(2:end)+dx(1:end-1)); 
    case 3  % Weighted mean
        alpha1_face = (alpha1(2:end).*dx(2:end)+alpha1(1:end-1).*dx(1:end-1))./(dx(2:end)+dx(1:end-1)); 
end

gamma = alpha1_face./(dx(2:end)+dx(1:end-1)); 

Am = diag(gamma,-1) + diag([-gamma(1); -gamma(2:end)-gamma(1:end-1); -gamma(end)])+diag(gamma,1); 

Aw0 = diag(2./(alpha0)); 
Aw = Aw0*Am; 
end
function [ p ] = fcn_system_vectors( p,init_cond,auxpar)
%-------------------------------------------------------------------------%
%- Converts the specified parameters into vectors, and computes the ------%
%- derived grid and electrode quantities. --------------------------------%
%-------------------------------------------------------------------------%
p.nn = p.grid.nn; p.ns = p.grid.ns; p.np = p.grid.np; 
p.nrn = p.grid.nrn; p.nrp = p.grid.nrp;
p.nnp = p.nn+p.np;
p.nns = p.nn+p.ns;
p.nx = p.nn + p.ns + p.np; 
p.nrt = p.nrn*p.nn+p.nrp*p.np;
p.nt = p.nrt+2*p.nx+p.nnp; 

p.dx_n = p.delta_neg / p.nn;                                                
p.dx_s = p.delta_sep / p.ns;           
p.dx_p = p.delta_pos / p.np;           

p.dr_n=p.R_neg/(p.nrn-1);
p.dr_p=p.R_pos/(p.nrp-1);


% k0_neg/k0_pos may be given as scalars or as functions of T. Scalars are
% wrapped as functions of T (ignoring their input), so that p.k0f is always a
% function handle that the simulation loop can re-evaluate at the current
% temperature.
if not(isa(p.k0_neg,'function_handle')) p.k0_neg = @(T) p.k0_neg; end
if not(isa(p.k0_pos,'function_handle')) p.k0_pos = @(T) p.k0_pos; end
p.k0 = @(T) [p.k0_neg(T)*ones(p.nn,1); p.k0_pos(T)*ones(p.np,1)];
p.k0f = p.k0;

p.Rs = [p.R_neg*ones(p.nn,1); p.R_pos*ones(p.np,1)]; 
if length(p.Rf_neg)<p.nn
    p.Rf = [p.Rf_neg*ones(p.nn,1); p.Rf_pos*ones(p.np,1)];
else
    p.Rf = [p.Rf_neg; p.Rf_pos*ones(p.np,1)];
end

p.eps_e = [p.epse_neg*ones(p.nn,1); p.epse_sep*ones(p.ns,1); p.epse_pos*ones(p.np,1)];
p.eps_s = [p.epss_neg*ones(p.nn,1); p.epss_pos*ones(p.np,1)];
p.dx = [p.dx_n*ones(p.nn,1); p.dx_s*ones(p.ns,1); p.dx_p*ones(p.np,1)]; 
p.brug = [p.p_neg*ones(p.nn,1); p.p_sep*ones(p.ns,1); p.p_pos*ones(p.np,1)]; 
p.alpha_c = (1-p.alpha_a);  % Charge transfer coefficient (cathodic) [-]

p.sigma_eff_neg = p.sigma_neg.*p.epss_neg;  % Effective solid-phase conductivity at the neg. electrode [S/m]
p.sigma_eff_pos = p.sigma_pos*p.epss_pos;  % Effective solid-phase conductivity at the pos. electrode [S/m]
p.sigma_eff = [p.sigma_eff_neg*ones(p.nn,1); p.sigma_eff_pos*ones(p.np,1)];
p.a_s_neg = 3*p.epss_neg/p.R_neg;  % Specific interfacial surface area at the neg. electrode [1/m]
p.a_s_pos = 3*p.epss_pos/p.R_pos;  % Specific interfacial surface area at the pos. electrode [1/m]
p.a_s = [p.a_s_neg*ones(p.nn,1); p.a_s_pos*ones(p.np,1)];

parnames = {'kappa' 'dlnfdce' 'Ds_pos'};
% Positions of these parameters in set_simp, which is ordered as
% [kappa De dlnfdce Ds_pos butler_volmer solid_phase_diffusion]
simp_idx = [1 3 4];

% A parameter that is a number, or has simplification 2, is replaced by a constant
for i = 1:length(parnames)
    name = parnames{i};
    if not(isa(p.(name),'function_handle')) || p.set_simp(simp_idx(i))==2
        value = p.(name);
        if isa(value,'function_handle')
            if nargin(value)>1
                % The first input is a concentration, except for Ds_pos, where it is
                % a stoichiometry
                if strcmp(name,'Ds_pos')
                    value = value((p.s0_pos+p.s100_pos)/2,p.T_amb);
                else
                    value = value(p.ce0,p.T_amb);
                end
            else
                value = value(p.T_amb);
            end
        end
        p.(name) = @(c,T) value;
        % A constant kappa or dlnfdce needs no updating. The flag of Ds_pos is left as
        % specified, because it also determines how Ds_neg is treated
        if not(strcmp(name,'Ds_pos'))
            p.set_simp(simp_idx(i)) = 2;
        end
    elseif nargin(p.(name))==1 && not(strcmp(name,'Ds_pos'))
        % A function with one input is a function of temperature; kappa and dlnfdce
        % are evaluated with two inputs further on
        function_of_T = p.(name);
        p.(name) = @(c,T) function_of_T(T);
    end
end
if not(isa(p.De,'function_handle')) p.De = @(T) p.De; end 
if not(isa(p.i0sei,'function_handle')) p.i0sei = @(T) p.i0sei; end 
if not(isa(p.Ds_neg,'function_handle')) p.Ds_neg = @(T) p.Ds_neg; end
% A static, stoichiometry-dependent Ds_neg is evaluated in the middle of the window
if p.set_simp(4)==2 && nargin(p.Ds_neg)>1
    value_Ds_neg = p.Ds_neg((p.s0_neg+p.s100_neg)/2,p.T_amb);
    p.Ds_neg = @(T) value_Ds_neg;
end

% Default entropy change, normalized with the stoichiometry window of this cell
if ischar(p.dU_dT_neg) || isstring(p.dU_dT_neg)
    s0n = p.s0_neg; s100n = p.s100_neg;
    p.dU_dT_neg = @(x) 0.00192209526443574*((x-s0n)/(s100n-s0n)).^4 + -0.00470201188333028*((x-s0n)/(s100n-s0n)).^3 + 0.00456069824513835*((x-s0n)/(s100n-s0n)).^2 + -0.00209506053870547*((x-s0n)/(s100n-s0n)) + 0.000210893728587236;
end
if ischar(p.dU_dT_pos) || isstring(p.dU_dT_pos)
    s0p = p.s0_pos; s100p = p.s100_pos;
    p.dU_dT_pos = @(x) -0.000272434021901448*exp(0.893333198729898*((x-s100p)/(s0p-s100p))) + 0.000623443244648843*exp(-9.43437509677502*((x-s100p)/(s0p-s100p)));
end
if not(isa(p.dU_dT_neg,'function_handle')) p.dU_dT_neg= @(stoich) p.dU_dT_neg*ones(p.nn,1); end
if not(isa(p.dU_dT_pos,'function_handle')) p.dU_dT_pos= @(stoich) p.dU_dT_pos*ones(p.np,1); end


p.kappa_eff = @(c,T) p.kappa(c,T).*p.eps_e.^p.brug;  % Effective electrolyte conductivity [S/m]
p.nu = @(c,T) 2*p.R*T*p.kappa_eff(c,T)*(p.t_plus-1)/p.F.*(1+p.dlnfdce(c,T)); 
if nargin(p.De)>1
    p.De_eff = @(c,T) p.De(c,T).*p.eps_e.^p.brug; 
else
    p.De_eff = @(T) p.De(T).*p.eps_e.^p.brug; 
end

% Indices of the electrode nodes (negative and positive) within the full grid
p.elec_range = [linspace(1,p.nn,p.nn) linspace(p.nns+1,p.nx, p.np)];

% Optionally use user-specified maximum solid-phase concentrations (see also below)
if nargin>3
    if isfield(auxpar,'cs_max_neg')
        p.cs_max_neg = auxpar.cs_max_neg;
    end
    if isfield(auxpar,'cs_max_pos')
        p.cs_max_pos = auxpar.cs_max_pos;
    end
end

% Stoichiometries of the fresh cell, and the maximum concentrations that follow from
% the capacity Cbat
p.s100_neg_fresh = p.s100_neg; p.s0_neg_fresh = p.s0_neg; 
p.s100_pos_fresh = p.s100_pos; p.s0_pos_fresh = p.s0_pos; 

p.sd_neg = p.s100_neg_fresh-p.s0_neg_fresh; 
p.sd_pos = p.s0_pos_fresh-p.s100_pos_fresh;  
p.cs_max_neg = p.Cbat/(p.epss_neg*p.delta_neg*p.A_surf*p.F*p.sd_neg); 
p.cs_max_pos = p.Cbat/(p.epss_pos*p.delta_pos*p.A_surf*p.F*p.sd_pos); 

% Re-apply user-specified maximum concentrations (not used when ageing is enabled)
if nargin>3 && p.ageing==0
    if isfield(auxpar,'cs_max_neg')
        p.cs_max_neg = auxpar.cs_max_neg;
    end
    if isfield(auxpar,'cs_max_pos')
        p.cs_max_pos = auxpar.cs_max_pos;
    end
end

% Equilibrium potentials and their derivatives
[p] = deter_equil(p); 


% Open-circuit voltages at 100% and 0% SoC of the fresh cell
p.OCV_max = p.U_pos(p.s100_pos_fresh)-p.U_neg(p.s100_neg_fresh); 
p.OCV_min = p.U_pos(p.s0_pos_fresh)-p.U_neg(p.s0_neg_fresh); 

% With ageing, update the capacity and stoichiometry window to the initial aged state
if p.ageing
    se_init = [p.s100_neg; p.s100_pos; p.s0_neg; p.s0_pos]; 
    if isstruct(init_cond)
        Cl_prevt = init_cond.Closs;
    elseif length(init_cond)>1
        se_init = [p.s100_neg; p.s100_pos; p.s0_neg; p.s0_pos]; 
        Cl_prevt = fcn_Q_inv(init_cond(2),se_init,0,p);
    else
        Cl_prevt = p.Closs_init; 
    end
    [p.Cbat,sbat] = fcn_Q(Cl_prevt,se_init,0,p);
    p.s0_neg = sbat(3); p.s100_neg = sbat(1);
    p.s0_pos = sbat(4); p.s100_pos = sbat(2);
    p.i0seif = p.i0sei; 
end




% Maximum concentrations per node (cs_bar_max) and per radial grid point (cs_max)
p.cs_bar_max = [p.cs_max_neg*ones(p.nn,1); p.cs_max_pos*ones(p.np,1)];
p.cs_max = [p.cs_max_neg*ones(p.nn*p.nrn,1); p.cs_max_pos*ones(p.np*p.nrp,1)];


end

function static_T = check_static_parameters(p,user_fields)
% For each parameter that simplification 2 keeps constant, determine numerically
% whether it depends on concentration (electrolyte parameters) or stoichiometry (Ds),
% and on temperature. A function with two inputs is f(c,T), or f(stoich,T) for Ds; a
% function with one input is f(T). An ignored concentration or stoichiometry dependence
% is reported here, for user-specified parameters only (the default kappa and dlnfdce
% depend on concentration, and are static by default on purpose). The names of the
% temperature-dependent parameters are returned.
names = {'kappa' 'De' 'dlnfdce' 'Ds_pos' 'Ds_neg'};
simp_idx = [1 2 3 4 4];  % Ds_neg shares the setting of Ds_pos
static_T = {};
static_c = {};
for i = 1:length(names)
    f = p.(names{i});
    if p.set_simp(simp_idx(i))~=2 || not(isa(f,'function_handle'))
        continue
    end
    switch names{i}
        case 'Ds_pos'
            points = linspace(p.s0_pos,p.s100_pos,5);
        case 'Ds_neg'
            points = linspace(p.s0_neg,p.s100_neg,5);
        otherwise
            points = p.ce0*[0.5 1 1.5];
    end
    if nargin(f)>1
        at_T_amb = arrayfun(@(x) f(x,p.T_amb),points);
        warmer = arrayfun(@(x) f(x,p.T_amb+20),points);
    else
        at_T_amb = f(p.T_amb);
        warmer = f(p.T_amb+20);
    end
    tolerance = 1e-8*max(abs(at_T_amb));
    if max(at_T_amb)-min(at_T_amb)>tolerance && any(strcmp(names{i},user_fields))
        static_c{end+1} = names{i};
    end
    if max(abs(warmer-at_T_amb))>tolerance
        static_T{end+1} = names{i};
    end
end
if not(isempty(static_c)) && p.verbose>0
    warning('TOOFAB:staticConcentrationDependence', ['%s: dependence on concentration or stoichiometry ignored ' ...
        '(simplification 2 in set_simp keeps a constant value, taken at ce0, or for Ds in the middle of the ' ...
        'stoichiometry window). Use 0 or 1 to keep the dependence.'], strjoin(static_c,', '))
end
end

function p = deter_equil(p)
% Determine the equilibrium potentials and their derivatives on a uniform
% stoichiometry grid. If equil_mode = 1, only the EMF is specified, and U_pos is
% reconstructed from the EMF and U_neg.
npoints = 1000;
x = linspace(0,1,npoints); 
w = linspace(p.s0_neg, p.s100_neg,npoints);  % Negative-electrode stoichiometry grid
z = linspace(p.s0_pos, p.s100_pos,npoints);  % Positive-electrode stoichiometry grid

if p.equil_mode
    EMF = p.EMF(x); 
    U_neg = p.U_neg(w); 
    U_pos = EMF+U_neg; 
    p.EMF = griddedInterpolant(x,EMF); 
    % Mean slopes of the EMF and U_neg over the 20-80% range of the grid define the slope
    % of a linear extension of U_pos over the first 20%.
    x_2080 = x(npoints*0.2+1:npoints*0.8); 
    w_2080 = w(npoints*0.2+1:npoints*0.8); 

    temp = p.EMF(x_2080); 
    dtemp  = (temp(2:end)-temp(1:end-1))/(x(2)-x(1)); 
    EMF_mean = mean(dtemp); 

    temp = p.U_neg(w_2080); 
    dtemp  = (temp(2:end)-temp(1:end-1))/(w(2)-w(1)); 
    U_neg_mean = mean(dtemp); 

    U_pos_mean = -(EMF_mean+U_neg_mean); 

    a = U_pos_mean; 
    b = U_pos(npoints*0.2+1)-a*z(npoints*0.2+1); 

    U_pos_end = @(z) a*z+b; 

    U_pos_out1 = [U_pos_end(z(1:npoints*0.2+1)) U_pos(npoints*0.2+2:end)]; 

    U_neg_out1 = U_pos_out1-EMF; 

    U_pos_out = griddedInterpolant(flip(z),flip(U_pos_out1)); 
    U_neg_out = griddedInterpolant([0 w],[2 U_neg_out1]); 

    U_pos_full = U_pos_out(x); 
    U_neg_full = U_neg_out(x); 
    
    p.U_pos_out = griddedInterpolant(x,U_pos_full,'linear','linear'); 
    p.U_neg_out= griddedInterpolant(x,U_neg_full,'linear','linear');  
    
    p.U_pos = @(z) qinterp1(x',U_pos_full',z); 
    p.U_neg= @(w) qinterp1(x',U_neg_full',w);  
else
    % U_neg and U_pos specified directly
    U_neg = p.U_neg(w);
    U_pos = p.U_pos(z);
    EMF = U_pos-U_neg;
    p.EMF = griddedInterpolant(x,EMF);
    U_pos_full = p.U_pos(x); 
    U_neg_full = p.U_neg(x); 
    p.U_neg_out = p.U_neg;
    p.U_pos_out = p.U_pos;
end

if size(U_neg_full,1)>1
    U_neg_full = U_neg_full';
    U_pos_full = U_pos_full';
end
% Derivatives with respect to the stoichiometry by finite differences, extrapolated
% onto the full grid
dU_neg = (U_neg_full(2:end)-U_neg_full(1:end-1))./(x(2:end)-x(1:end-1)); 
dU_pos = (U_pos_full(2:end)-U_pos_full(1:end-1))./(x(2:end)-x(1:end-1)); 
dU_neg_more = interp1(x(2:end)',dU_neg',x,'linear','extrap');
dU_pos_more = interp1(x(2:end)',dU_pos',x,'linear','extrap');
p.dU_pos = @(z) qinterp1(x',dU_pos_more',z); 
p.dU_neg= @(w) qinterp1(x',dU_neg_more',w);  
end

function p = process_param(p,param)
parnames = {'kappa' 'De' 'dlnfdce' 'Ds_pos' 'butler_volmer' 'solid_phase_diffusion'}; 
gridnames = {'nn' 'ns' 'np' 'nrn' 'nrp'}; 

% Copy all user-specified parameters (the grid struct is handled separately below)
f = fieldnames(param);
for i = 1:length(f)
    if not(strcmp(f{i},'grid'))
        p.(f{i}) = param.(f{i});
    end
end

% Use the EMF-based equilibrium mode if the EMF is given without both U_neg and U_pos
if isfield(param,'EMF') && not(isfield(param,'EMF') && isfield(param,'U_neg') && isfield(param,'U_pos'))
    p.equil_mode = 1;
else
    p.equil_mode = 0;
end

% Simplifications can be specified by name (simp) or as a vector (set_simp)
if isfield(param,'simp')
    for k = 1:6
        if isfield(param.simp,parnames{k})
            p.set_simp(k) = param.simp.(parnames{k}); 
        end
        p.simp.(parnames{k}) = p.set_simp(k); 
    end
end

if isfield(param,'set_simp')
    p.set_simp = param.set_simp; 
    for k = 1:6
        p.simp.(parnames{k}) = p.set_simp(k); 
    end
end

% Grid sizes can be specified by name (grid) or as a vector (set_grid)
if isfield(param,'grid')
    for k = 1:5
        if isfield(param.grid,gridnames{k})
            p.grid.(gridnames{k}) = param.grid.(gridnames{k});
            p.set_grid(k) = p.grid.(gridnames{k}); 
        end  
    end
end

if isfield(param,'set_grid')
    for k = 1:5
        p.grid.(gridnames{k}) = param.set_grid(k); 
    end
    p.set_grid = param.set_grid; 
end

end

function p = default_parameters()
%-------------------------------------------------------------------------%
%- Simulation parameters -------------------------------------------------%
%-------------------------------------------------------------------------%
p.dt = 1;  % Time step [s]
% Number of nodes (spatial discretization)
p.grid.nn = 10;  % Across the negative electrode
p.grid.ns = 10;  % Across the separator
p.grid.np = 10;  % Across the positive electrode
p.grid.nrn = 10;  % In the radial direction in the negative electrode
p.grid.nrp = 10;  % In the radial direction in the positive electrode
p.set_grid = [p.grid.nn p.grid.ns p.grid.np p.grid.nrn p.grid.nrp];  % Compact specification of the grid parameters
 
p.tol = 1e-3;  % Convergence tolerance for Newton's method
p.iter_max = 1e2;  % Maximum number of iterations of Newton's method for solving the algebraic equations
p.Vmin = 2.4; p.Vmax = 6;  % Minimum and maximum allowable voltages [V]. If these bounds are exceeded, the simulation stops
% Verbosity of the toolbox. Allowable settings:
%   0: no output
%   1: only indicate the start and end of the simulation, with computation time
%   2: in addition to 1, show current and voltage while simulating
p.verbose = 2;

p.current_interp = 'linear';  % Interpolation method if input is given as an array. Choose any of the methods supported by MATLAB's griddedInterpolant
p.current_extrap = 'linear';  % Extrapolation method if input is given as an array. Choose any of the methods supported by MATLAB's griddedInterpolant

p.fvm_method = 1;  % Method for computing the face values in the FVM discretization. 1: harmonic mean, 2: linear variation, 3: weighted mean
p.thermal_dynamics = 0;  % Toggles thermal dynamics (0: off, 1: on)
p.T_amb = 298.15;  % Ambient temperature [K]
p.Closs_init = 0;  % Initial condition for the capacity loss due to side reactions [C]
p.ageing=0;  % Toggles ageing (0: off, 1: on)
p.ageingMech.Oxidation = 0;  % Cathode oxidation (0: off, 1: on)
p.ageingMech.SEI = 0;  % SEI formation (0: off, 1: on)
p.ageingMech.LPL = 0;  % Lithium plating (0: off, 1: on)
p.ageingMech.LimitedSEI = 0;  % Film-resistance-limited SEI growth (0: off, 1: on)
% Specification of simplifications. See Ref 1 for how the simplifications
% are defined. Note that choosing 0 is not recommended for the
% simplifications on the parameters kappa, De, dlnfdce and Ds_pos, since it
% increases computation time without a significant difference in model accuracy.
p.simp.kappa = 2;  % Choice of simplification for kappa. Choices: 0: no simplification, 1: [S2-I], 2: [S2-II]
p.simp.De = 2;  % Choice of simplification for De. Choices: 0: no simplification, 1: [S2-I], 2: [S2-II]
p.simp.dlnfdce = 2;  % Choice of simplification for dlnfdce. Choices: 0: no simplification, 1: [S2-I], 2: [S2-II]
p.simp.Ds_pos = 2;  % Choice of simplification for Ds_pos. Choices: 0: no simplification, 1: [S2-I], 2: [S2-II]
p.simp.butler_volmer = 1;  % Choice of simplification for the butler-volmer equation. Choices: 0: no simplification, 1: [S1] (linearized Butler-Volmer)
p.simp.solid_phase_diffusion = 0;  % Choice of simplification for solid-phase diffusion. Choices: 0: no simplification, 1: simplified (reduced-order) model

p.set_simp = [2 2 2 2 1 0];  % Compact specification of the simplifications, in the order of the p.simp fields above
%-------------------------------------------------------------------------%
%- DFN model parameters --------------------------------------------------%
%- Most of the default parameters are taken from Torchio et al. (2016). --%
%-------------------------------------------------------------------------%
% Physical constants
p.F = 96487; %Faraday's constant [C/mol]
p.R = 8.314; %Ideal gas constant [J/mol/K]
F = p.F; R = p.R; T_amb = p.T_amb; 
% Lengths
p.delta_neg = 8.8e-5;  % Neg. electrode thickness [m]
p.delta_pos = 8e-5;  % Pos. electrode thickness [m]
p.delta_sep = 2.5e-5;  % Separator thickness [m]
p.R_neg = 2e-6;  % Particle radius in the neg. electrode [m]
p.R_pos = 2e-6;  % Particle radius in the pos. electrode [m]

% Volume fractions and Bruggeman constants
p.epse_neg = 0.485;  % Electrolyte volume fraction at the neg. electrode [-]
p.epse_pos = 0.385;  % Electrolyte volume fraction at the pos. electrode [-]
p.epse_sep = 0.724;  % Electrolyte volume fraction in the separator [-]
p.epss_neg = 0.4824;  % Active material volume fraction at the neg. electrode [-]
p.epss_pos = 0.59;  % Active material volume fraction at the pos. electrode [-]
p.p_neg = 4;  % Bruggeman constant at the neg. electrode [-]
p.p_pos = 4;  % Bruggeman constant at the pos. electrode [-]
p.p_sep = 4;  % Bruggeman constant at the separator [-]

p.Ds_neg = @(T) 1.0459e-14*exp(-5000/p.R*(1/T-1/T_amb));  % Solid-phase Li diffusion coefficient at the neg. electrode [m^2/s]
% Ds_neg and Ds_pos can be specified either as a scalar or as an anonymous function with inputs
% stoichiometry (cs/cs_max, between 0 and 1) and temperature, or temperature only
p.Ds_pos = @(T) 4.6809e-12*exp(-5000/p.R*(1/T-1/T_amb));  % Solid-phase Li diffusion coefficient at the pos. electrode [m^2/s]

p.Rf_neg = 5.5e-3;  % SEI film resistance in the negative electrode [Ohm*m^2]
p.Rf_pos = 0;  % SEI film resistance in the positive electrode [Ohm*m^2]
% Transport properties
p.t_plus = 0.364;  % Li+ transference number [-]

% Electrode plate area
p.A_surf = 1;  % Electrode plate area [m^2]
p.R_cc = 0;  % Overall current collector resistance

% Transfer coefficient of surface reaction
p.alpha_a = 0.5;  % Charge transfer coefficient (anodic) [-]. The cathodic coefficient alpha_c is computed automatically from alpha_a+alpha_c = 1

% Reaction rate constants
% Reaction rates can be specified either as a scalar or an anonymous function with input temperature
p.k0_neg = @(T) 5.031e-11*F*exp(-5000/R*(1/T-1/T_amb));  % Kinetic constant in the neg. electrode [mol^(-3/2)*m^(-1/2)*s^(-1)]
p.k0_pos = @(T) 2.334e-11*F*exp(-5000/R*(1/T-1/T_amb));  % Kinetic constant in the pos. electrode [mol^(-3/2)*m^(-1/2)*s^(-1)]

% Solid-phase conductivity [S/m]
p.sigma_neg = 100;  % In the negative electrode
p.sigma_pos = 100;  % In the positive electrode

% Stoichiometries [-]
p.s0_neg = 0.01429;  % At 0% SoC in the neg. electrode of a fresh cell
p.s100_neg = 0.85510;  % At 100% SoC in the neg. electrode of a fresh cell
p.s100_pos = 0.49550;  % At 100% SoC in the pos. electrode of a fresh cell
p.s0_pos = 0.99174;  % At 0% SoC in the pos. electrode of a fresh cell

p.ce0 = 1000;  % Average electrolyte concentration [mol/m^3]

cs_max_pos = 51554;  % Maximum solid-phase concentration at the pos. electrode [mol/m^3]. Only used to compute Cbat, so it does not need to be specified

p.Cbat = -(p.s100_pos-p.s0_pos)*p.epss_pos*p.delta_pos*p.A_surf*p.F*cs_max_pos;  % Reversible capacity of the battery [C]

% Transport parameters kappa, dlnfdce and De can be specified either as a
% scalar or an anonymous function with inputs concentration [mol/m^3] and
% temperature, or temperature only
p.kappa = @(c,T)(1e-4*c.*((-10.5+0.668*1e-3*c+0.494*1e-6*c.^2) +(0.074  -1.78*1e-5*c -8.86*1e-10*c.^2).*T + (-6.96*1e-5+2.8*1e-8*c).*T.^2).^2);  % Electrolyte ionic conductivity [S/m]
p.dlnfdce = @(c,T) (0.601-0.24*(c/1000).^0.5+0.983.*(1-0.0052*(T-294))*(c/1000).^1.5)*(1-p.t_plus)^-1-1;  % Derivative of the log activity coefficient with respect to the log concentration [-]
p.De = @(T) 2.0524e-10*exp((5000/(8.3145))*((1/298)-(1/T)));  % Electrolyte diffusion coefficient [m^2/s]

% Equilibrium potentials
% Must be anonymous functions with the stoichiometry as input
p.equil_mode=0;  % Equilibrium mode (set by process_param). 0: U_neg and U_pos specified, 1: EMF specified
% Positive-electrode equilibrium potential [V]
p.U_pos = @(theta_p) (-4.656+88.669*theta_p.^2 - 401.119*theta_p.^4 + 342.909*theta_p.^6 - 462.471*theta_p.^8 + 433.434*theta_p.^10)./...
               (-1+18.933*theta_p.^2-79.532*theta_p.^4+37.311*theta_p.^6-73.083*theta_p.^8+95.96*theta_p.^10);

% Negative-electrode equilibrium potential [V]
p.U_neg = @(theta_n) 0.7222 + 0.1387*theta_n + 0.029*theta_n.^0.5 - 0.0172./theta_n + 0.0019./...
                        theta_n.^1.5 + 0.2808*exp(0.9-15*theta_n)-0.7984*exp(0.4465*theta_n - 0.4108);
%-------------------------------------------------------------------------%
%- Lumped thermal model parameters ---------------------------------------%
%- Most of the default parameters are taken from Torchio et al. (2016). --%
%-------------------------------------------------------------------------%
% Entropy change.
% Can be specified either as a scalar value or an anonymous function with
% the stoichiometry as input.
s0_neg = p.s0_neg; s100_neg = p.s100_neg; 
s0_pos = p.s0_pos; s100_pos = p.s100_pos; 
% 'default': a function of the stoichiometry normalized by the stoichiometry
% window (s0 to s100) of the simulated cell. This is resolved in
% fcn_system_vectors, such that it follows the stoichiometries that you
% specify (or estimate) for the cell.
p.dU_dT_neg = 'default';
p.dU_dT_pos = 'default';

p.m = 0.45;  % Mass of the cell [kg]
p.hc = 0.8915;  % Convective heat transfer coefficient [W/K]
p.Cp = 500;  % Specific heat capacity [J/kg/K]

% Ageing parameters
p.i0ox = 7e-42;
p.i0sei = 0.016;
p.i0lpl=4e-4;
p.ac_sei=0.5;
p.ac_lpl=0.7;
p.aa_ox=0.5;
p.B1_l=15;
p.B2_l=-5;
p.B1_s=25;
p.B2_s=-5;
p.BO=5;
p.lamda_sei=15;
p.TotCycle=1;

end


% Functions for printing
function dispstat(TXT,varargin)
% Prints overwritable message to the command line. If you dont want to keep
% this message, call dispstat function with option 'keepthis'. If you want to
% keep the previous message, use option 'keepprev'. First argument must be
% the message.
% IMPORTANT! In the firt call, option 'init' must be used for initialization purposes.
% Options:
%     'init'      this must be called in the begining. Otherwise, it can overwrite the previous outputs on the command line.
%     'keepthis'    the message will be persistent, wont be overwritable,
%     'keepprev'  the previous message wont be overwritten. New message will start from next line,
%     'timestamp' current time hh:mm:ss will be appended to the begining of the message.
% Example:
%   clc;
%   fprintf('12345677890\n');
%   dispstat('','init')      %Initialization. Does not print anything.
%   dispstat('Time stamp will be written over this text.'); % First output
%   dispstat('is current time.','timestamp','keepthis'); % Overwrites the previous output but this output wont be overwritten.
%   dispstat(sprintf('*********\nDeveloped by %s\n*********','Kasim')); % does not overwrites the previous output
%   dispstat('','timestamp','keepprev','keepthis'); % does not overwrites the previous output
%   dispstat('this wont be overwriten','keepthis');
%   dispstat('dummy dummy dummy');
%   dispstat('final stat');
% % Output:
%     12345677890
%     15:15:34 is current time.
%     *********
%     Developed by Kasim
%     *********
%     15:15:34 
%     this wont be overwriten
%     final stat
% Copyright (c) 2013, kasim tasdemir
% All rights reserved.


% **********
% **** Options
keepthis = 0; % option for not overwriting
keepprev = 0;
timestamp = 0; % time stamp option
init = 0; % is it initialization step?
if ~isstr(TXT)
    return
end
persistent prevCharCnt;
if isempty(prevCharCnt)
    prevCharCnt = 0;
end
if nargin == 0
    return
elseif nargin > 1
    for i = 2:nargin
        eval([varargin{i-1} '=1;']);
    end
end
if init == 1
    prevCharCnt = 0;
    return;
end
if isempty(TXT) && timestamp == 0
    return
end
if timestamp == 1
    c = clock; % [year month day hour minute seconds]
    txtTimeStamp = sprintf('%02d:%02d:%02d ',c(4),c(5),round(c(6)));
else
    txtTimeStamp = '';
end
if keepprev == 1
    prevCharCnt = 0;
end
% *************** Make safe for fprintf, replace control charachters
TXT = strrep(TXT,'%','%%');
TXT = strrep(TXT,'\','\\');
% *************** Print
TXT = [txtTimeStamp TXT '\n'];
fprintf([repmat('\b',1, prevCharCnt) TXT]);
nof_extra = length(strfind(TXT,'%%'));
nof_extra = nof_extra + length(strfind(TXT,'\\'));
nof_extra = nof_extra + length(strfind(TXT,'\n'));
prevCharCnt = length(TXT) - nof_extra; %-1 is for \n
if keepthis == 1
    prevCharCnt = 0;
end
end
function print_loop(t1,time_max,i_app,V,k,sim_time,mem)
dispstat(sprintf(['-------------------------------------------\nTime: %g/',num2str(time_max),...
    ' (%.0f %%) \ni_app: %g A\nVoltage: %g V\nNumber of iterations for convergence: \nCycle Number: %d \nTime elapsed: ',num2str(sim_time,'%2.2f'),'\n-------------------------------------------'],...
    t1,t1/time_max*100,i_app,V,k, mem.CycleNo));
end

function Yi = qinterp1(x,Y,xi,methodflag)
% Performs fast interpolation compared to interp1
%
% qinterp1 provides a speedup over interp1 but requires an evenly spaced
% x array.  As x and y increase in length, the run-time for interp1 increases
% linearly, but the run-time for
% qinterp1 stays constant.  For small-length x, y, and xi, qinterp1 runs about
% 6x faster than interp1.
%
%
% Usage:
%   yi = qinterp1(x,Y,xi)  - Same usage as interp1
%   yi = qinterp1(x,Y,xi,flag)
%           flag = 0       - Nearest-neighbor
%           flag = 1       - Linear (default)
%
% Example:
%   x = [-5:0.01:5];   y = exp(-x.^2/2);
%   xi = [-4.23:0.3:4.56];
%   yi = qinterp1(x,y,xi,1);
%
% Usage restrictions
%    x must be monotonically and evenly increasing
%    e.g.,  x=-36:0.02:123;
%
%    Y may be up to two-dimensional
%
% Using with non-evenly spaced arrays:
%   Frequently the user will wish to make interpolations "on the fly" from
%   a fixed pair of library (i.e., x and y) vectors.  In this case, the
%   user can generate an equally-spaced set of library data by calling
%   interp1 once, and then storing this library data in a MAT-file or
%   equivalent.  Because the speed of qinterp1 is independent of the length
%   of the library vectors, the author recommends over-sampling this
%   generated set untill memory considerations start limitting program speed.
%
%   If the user wishes to use two or more spacings (i.e., a closely-spaced
%   library in the region of fine features, and a loosely-spaced library in
%   the region of coarse features), just create multiple libraries, record
%   the switching points, and send the search data to different qinterp1
%   calls depending on its value.
%
%   Example:
%       x1 = [-5:0.01:5];   x2 = [-40:1:-5 5:1:40];
%       y1 = exp(-x1.^2/3); y2 = exp(-x2.^2/3);
%       xi = [-30:0.3:30];
%       in = xi < 5 & xi > -5;
%       yi(in) = qinterp1(x1,y1,xi(in));
%       yi(~in) = qinterp1(x2,y2,xi(~in));

% Author: N. Brahms
% Copyright 2006

% Forces vectors to be columns
x = x(:); xi = xi(:);
sx = size(x); sY = size(Y);
if sx(1)~=sY(1)
    if sx(1)==sY(2)
        Y = Y';
    else
        error('x and Y must have the same number of rows');
    end
end

if nargin>=5
    method=methodflag;
else
    method = 1;    % choose nearest-lower-neighbor, linear, etc.
                   % uses integer over string for speed
end

% Gets the x spacing
ndx = 1/(x(2)-x(1)); % one over to perform divide only once
xi = xi - x(1);      % subtract minimum of x

% Fills Yi with NaNs
s = size(Y);
if length(s)>2
    error('Y may only be one- or two-dimensional');
end
Yi = NaN*ones(length(xi),s(2));

switch method
    case 0 %nearest-neighbor method
        rxi = round(xi*ndx)+1;        % indices of nearest-neighbors
        flag = rxi<1 | rxi>length(x) | isnan(xi);
                                      % finds indices out of bounds
        nflag = ~flag;                % finds indices in bounds
        Yi(nflag,:) = Y(rxi(nflag),:);
    case 1 %linear interpolation method
        fxi = floor(xi*ndx)+1;          % indices of nearest-lower-neighbors
        flag = fxi<1 | fxi>length(x)-1 | isnan(xi);
                                        % finds indices out of bounds
        nflag = ~flag;                  % finds indices in bounds
        Yi(nflag,:) = (fxi(nflag)-xi(nflag)*ndx).*Y(fxi(nflag),:)+...
            (1-fxi(nflag)+xi(nflag)*ndx).*Y(fxi(nflag)+1,:);
end
end