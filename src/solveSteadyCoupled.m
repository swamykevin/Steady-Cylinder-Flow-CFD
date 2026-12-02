function [state,history,cfg] = solveSteadyCoupled(initial,grid,ops,cfg)
%SOLVESTEADYCOUPLED Direct algebraic solution of the steady NS equations.
%
% Every linear solve advances an algebraic nonlinear iteration. There is no
% transient derivative and no pseudo-time term in the assembled equations.

state.u=initial.u;
state.v=initial.v;
state.p=initial.p;

history.Re=[];
history.xMomentum=[];
history.yMomentum=[];
history.continuity=[];
history.residualChange=[];
history.Cd=[];
history.Cl=[];
history.CdPressure=[];
history.CdViscous=[];
history.relaxation=[];
history.linearFlag=[];

sequence=cfg.solver.ReSequence;
if sequence(end)~=cfg.physics.ReD
    sequence=[sequence cfg.physics.ReD];
end
sequence=unique(sequence,'stable');
globalIter=0;

for iRe=1:numel(sequence)
    Re=sequence(iRe);
    cfg.physics.mu=cfg.physics.rho*cfg.physics.Uinf*cfg.physics.D/Re;
    ops=updateDiffusionOperator(ops,grid,cfg);
    fprintf('\n=== Coupled steady solve: Re_D = %g ===\n',Re);

    [current,~]=evaluateResiduals(state,grid,ops,cfg);
    previousResiduals=[current.xMomentum,current.yMomentum,current.continuity];
    stageConverged=false;
    for iter=1:cfg.solver.maxNonlinearIter
        globalIter=globalIter+1;
        [A,b]=assembleCoupledSystem(state,grid,ops,cfg);
        x0=[state.u;state.v;state.p];
        [xLinear,lin]=solveCoupledLinearSystem(A,b,x0,cfg);
        if lin.flag~=0
            error('Coupled linear solver failed at Re=%g, nonlinear iter=%d.',Re,iter);
        end

        delta=xLinear-x0;
        alpha=cfg.solver.coupledRelax;
        accepted=false;
        for trial=1:cfg.solver.maxLineSearch
            candidate.u=state.u+alpha*delta(1:grid.Nc);
            candidate.v=state.v+alpha*delta(grid.Nc+(1:grid.Nc));
            candidate.p=state.p+alpha*delta(2*grid.Nc+(1:grid.Nc));
            [trialResidual,~]=evaluateResiduals(candidate,grid,ops,cfg);
            if trialResidual.combined <= 1.15*current.combined || ...
                    alpha<=cfg.solver.minRelax
                accepted=true;
                break
            end
            alpha=max(0.5*alpha,cfg.solver.minRelax);
        end
        if ~accepted
            warning('Line search accepted its minimum algebraic relaxation.');
        end
        state=candidate;
        current=trialResidual;
        currentResiduals=[current.xMomentum,current.yMomentum,current.continuity];
        residualChange=max(abs(previousResiduals-currentResiduals));
        force=computeForceCoefficients(state,grid,cfg);

        history.Re(end+1,1)=Re;
        history.xMomentum(end+1,1)=current.xMomentum;
        history.yMomentum(end+1,1)=current.yMomentum;
        history.continuity(end+1,1)=current.continuity;
        history.residualChange(end+1,1)=residualChange;
        history.Cd(end+1,1)=force.Cd;
        history.Cl(end+1,1)=force.Cl;
        history.CdPressure(end+1,1)=force.CdPressure;
        history.CdViscous(end+1,1)=force.CdViscous;
        history.relaxation(end+1,1)=alpha;
        history.linearFlag(end+1,1)=lin.flag;

        if iter==1 || mod(iter,10)==0
            fprintf(['iter=%4d  Rx=%9.2e  Ry=%9.2e  Rc=%9.2e' ...
                     '  |dR|=%9.2e  Cd=%8.5f  Cl=%+9.2e  alpha=%.2f\n'], ...
                     iter,current.xMomentum,current.yMomentum, ...
                     current.continuity,residualChange, ...
                     force.Cd,force.Cl,alpha);
        end

        residualIsSmall=current.combined<=cfg.solver.nonlinearTol;
        residualIsStationary=residualChange<=cfg.solver.residualChangeTol;
        if residualIsSmall && residualIsStationary
            fprintf(['Converged Re_D=%g in %d nonlinear iterations: ' ...
                     'R=%.3e, |R_previous-R_current|=%.3e.\n'], ...
                     Re,iter,current.combined,residualChange);
            stageConverged=true;
            break
        end
        previousResiduals=currentResiduals;
    end
    if ~stageConverged
        warning(['Re_D=%g reached %d iterations without satisfying both ' ...
                 'R<=%.1e and |dR|<=%.1e. Final R=%.3e, |dR|=%.3e.'], ...
            Re,cfg.solver.maxNonlinearIter,cfg.solver.nonlinearTol, ...
            cfg.solver.residualChangeTol,current.combined,residualChange);
    end
end

cfg.physics.mu=cfg.physics.rho*cfg.physics.Uinf*cfg.physics.D/cfg.physics.ReD;
history.iteration=(1:globalIter)';
end
