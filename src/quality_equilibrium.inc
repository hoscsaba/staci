// Stationary finite-volume balances over the existing compiled transport graph.
// Included inside quality_general's private namespace: no second INP/reaction parser.
struct EquilibriumSystem {
  Config &c; Engine &engine; size_t ns, count;
  std::vector<size_t> first;
  std::vector<std::map<int,double>> linear;
  Vec rhs, scale, variable_scale, initial;
  std::vector<bool> fixed;
  struct ReactionBlock {size_t offset; const Pipe *pipe; size_t cell; double weight;};
  std::vector<ReactionBlock> reactions;
  json warnings=json::array();
  EquilibriumSystem(Config &config, Engine &e, bool use_guess=true):c(config),engine(e),ns(c.species.size()) {
    count=c.nodes.size()*ns;
    for(const auto &p:c.pipes){first.push_back(count);count+=p.cells.size()*ns;}
    require(count<=size_t(std::numeric_limits<int>::max()),"Equilibrium system exceeds sparse index capacity");
    linear.resize(count);rhs=Vec::Zero(count);scale=Vec::Ones(count);variable_scale=Vec::Ones(count);initial=Vec::Zero(count);fixed.assign(count,false);
    const auto eq=c.raw.value("equilibrium",json::object());
    auto guess=use_guess?eq.value("initial_guess",json::object()):json::object();
    auto seed=[&](size_t s,double v){return guess.contains(c.species[s].name)?guess[c.species[s].name].get<double>():v;};
    for(size_t n=0;n<c.nodes.size();++n)for(size_t s=0;s<ns;++s)initial[n*ns+s]=c.storage[s]=="water_volume"?seed(s,c.nodes[n].c[s]):0;
    for(size_t p=0;p<c.pipes.size();++p)for(size_t k=0;k<c.pipes[p].cells.size();++k)for(size_t s=0;s<ns;++s)initial[first[p]+k*ns+s]=seed(s,c.pipes[p].cells[k][s]);
    for(size_t i=0;i<count;++i){const auto &unit=c.species[i%ns].unit;double typical=unit=="s"?60.:unit=="%"?.1:unit=="kg/m3"?1e-6:unit=="mg/L"?.001:1.;variable_scale[i]=std::max({std::abs(initial[i]),c.numerics.Absolute(i%ns),typical});}
    // Incoming-flow dilution is the same stationary mixing convention used by
    // EpanetSteadyQualityModel; zero-storage links enter this graph directly.
    auto inflow=[&](size_t to,size_t from,double q){if(q>0){linear[to][int(to)]+=q;linear[to][int(from)]-=q;}};
    for(size_t pidx=0;pidx<c.pipes.size();++pidx){
      const auto &p=c.pipes[pidx];const size_t nc=p.cells.size();double dx=p.length/nc,vol=p.volume/nc;
      for(size_t k=0;k<nc;++k){
        reactions.push_back({first[pidx]+k*ns,&p,k,1});
        for(size_t s=0;s<ns;++s){
          size_t i=first[pidx]+k*ns+s;
          if(c.species[s].advected && p.q!=0){
            size_t up=p.q>0?(k?i-ns:p.a*ns+s):(k+1<nc?i+ns:p.b*ns+s);
            inflow(i,up,std::abs(p.q)/vol);
          }
          double g=c.species[s].diffusion/(dx*dx);
          if(k)inflow(i,i-ns,g);if(k+1<nc)inflow(i,i+ns,g);
          if(c.species[s].junction_coupled){
            double end=engine.conductance[pidx][s];
            if(k==0){inflow(i,p.a*ns+s,end/vol);inflow(p.a*ns+s,i,end);}
            if(k+1==nc){inflow(i,p.b*ns+s,end/vol);inflow(p.b*ns+s,i,end);}
          }
        }
      }
      for(size_t s=0;s<ns;++s)if(c.species[s].advected && p.q!=0){
        size_t down=p.q>0?p.b:p.a;size_t out=first[pidx]+(p.q>0?nc-1:0)*ns+s;
        inflow(down*ns+s,out,std::abs(p.q));
      }
    }
    for(const auto &l:c.links)for(size_t s=0;s<ns;++s)if(c.species[s].advected && l.q!=0){
      size_t up=l.q>0?l.a:l.b,down=l.q>0?l.b:l.a;inflow(down*ns+s,up*ns+s,std::abs(l.q));
    }
    const bool mixed=eq.value("tank_mode",std::string("fixed_initial_boundary"))=="mixed_storage";
    size_t tanks=0;
    for(size_t n=0;n<c.nodes.size();++n){
      auto &node=c.nodes[n];bool orphan=true;double diag=0;
      for(size_t s=0;s<ns;++s)if(c.storage[s]=="water_volume"){diag=std::max(diag,linear[n*ns+s][int(n*ns+s)]);if(diag>0)orphan=false;}
      if(node.kind=="tank"){
        ++tanks;
        if(mixed) require(std::abs(engine.netflow[n])<=1e-10+1e-6*diag,"No fixed-volume equilibrium for unbalanced tank "+node.id+"; use fixed_initial_boundary or a justified fixed-head model copy");
      }
      if((node.kind=="tank" && mixed) || (node.kind=="junction" && orphan)) reactions.push_back({n*ns,nullptr,n,node.kind=="tank"?node.volume:1});
      for(size_t s=0;s<ns;++s){size_t i=n*ns+s;
        if(c.species[s].advected && node.demand<0){linear[i][int(i)]+=-node.demand;rhs[i]+=-node.demand*c.species[s].initial;}
        if(c.storage[s]!="water_volume" || node.kind=="reservoir" || (node.kind=="tank"&&!mixed)) {fixed[i]=true;rhs[i]=node.c[s];}
      }
    }
    if(tanks&&!mixed)warnings.push_back({{"code","EQUILIBRIUM.TANK_BOUNDARIES"},{"count",tanks},{"message","Tanks are prescribed at initial quality; this is a hydraulic-snapshot boundary scenario, not tank-storage equilibrium."}});
    for(const auto &b:c.boundaries){size_t i=b.node*ns+b.species;fixed[i]=true;rhs[i]=b.at(0);}
    for(size_t i=0;i<count;++i){
      double rate=std::abs(linear[i][int(i)]);
      if(i>=c.nodes.size()*ns)rate=std::max(rate,1./86400.);
      if(fixed[i]){linear[i].clear();linear[i][int(i)]=1;initial[i]=rhs[i];rate=1;}
      scale[i]=std::max(rate,1e-30)*variable_scale[i];
    }
    for(const auto &b:reactions)for(size_t s=0;s<ns;++s)if(!fixed[b.offset+s])scale[b.offset+s]=std::max(scale[b.offset+s],b.weight/86400.*variable_scale[b.offset+s]);
  }
  Vec source(const ReactionBlock &b,const Vec &v) const {
    Vec y=v.segment(b.offset,ns);
    if(b.pipe){auto &p=*b.pipe;return c.model->Source(y,0,(b.cell+.5)*p.length/p.cells.size(),p.diameter,p.length,p.q/p.area,p.parameters);}
    return c.tankmodel->Source(y,0,0,1,1,0);
  }
  Vec residual(const Vec &v,std::vector<std::map<int,double>> *jac=nullptr) const {
    Vec f=-rhs;
    if(jac)*jac=linear;
    for(size_t i=0;i<count;++i)for(const auto &kv:linear[i])f[i]+=kv.second*v[kv.first];
    for(const auto &b:reactions){
      Vec value=source(b,v);
      for(size_t s=0;s<ns;++s)if(!fixed[b.offset+s])f[b.offset+s]-=b.weight*value[s];
      if(jac)for(size_t k=0;k<ns;++k){
        // Local block differentiation: cost grows with species, not network size.
        Vec pert=v.segment(b.offset,ns);double h=1e-6*std::max({std::abs(pert[k]),variable_scale[b.offset+k],1e-12});pert[k]+=h;
        Vec next;
        if(b.pipe){auto &p=*b.pipe;next=c.model->Source(pert,0,(b.cell+.5)*p.length/p.cells.size(),p.diameter,p.length,p.q/p.area,p.parameters);}
        else next=c.tankmodel->Source(pert,0,0,1,1,0);
        for(size_t s=0;s<ns;++s)if(!fixed[b.offset+s])(*jac)[b.offset+s][int(b.offset+k)]-=b.weight*(next[s]-value[s])/h;
      }
    }
    for(size_t i=0;i<count;++i){f[i]/=scale[i];if(jac)for(auto &kv:(*jac)[i])kv.second*=variable_scale[kv.first]/scale[i];}
    require(f.allFinite(),"Nonfinite equilibrium residual");return f;
  }
  std::string location(size_t i) const {
    auto species=c.species[i%ns].name;
    if(i<c.nodes.size()*ns)return "node "+c.nodes[i/ns].id+", species "+species;
    auto p=size_t(std::upper_bound(first.begin(),first.end(),i)-first.begin()-1);
    return "pipe "+c.pipes[p].id+", cell "+std::to_string((i-first[p])/ns)+", species "+species;
  }
  void assign(const Vec &v){
    for(size_t n=0;n<c.nodes.size();++n)c.nodes[n].c=v.segment(n*ns,ns);
    for(size_t p=0;p<c.pipes.size();++p){for(size_t k=0;k<c.pipes[p].cells.size();++k)c.pipes[p].cells[k]=v.segment(first[p]+k*ns,ns);c.pipes[p].outlet=c.pipes[p].q>=0?c.pipes[p].cells.back():c.pipes[p].cells.front();}
  }
};

Vec solve_equilibrium(EquilibriumSystem &system,json &record,
                      const std::function<void()> &progress={},bool continuation_enabled=true,int iteration_limit=-1) {
    Vec x=system.initial;
    auto eq=system.c.raw.value("equilibrium",json::object());int maxiter=eq.value("max_iterations",100);double tolerance=eq.value("residual_tolerance",1e-8);
    if(iteration_limit>=0)maxiter=std::min(maxiter,iteration_limit);
    record["residual_tolerance"]=tolerance;record["iterations"]=json::array();
    bool converged=false;size_t anchors=0;
    std::vector<double> homotopy=continuation_enabled?std::vector<double>{1.,.1,.01,.001,.0001,.00001,.000001,0.}:std::vector<double>{0.};size_t stage=0;Vec stage_start=x;double previous_lambda=1;int stage_begin=0;
    for(int it=0;it<=maxiter;++it){
      std::vector<std::map<int,double>> jac;Vec f=system.residual(x,&jac);double norm=f.cwiseAbs().maxCoeff();Eigen::Index worst;f.cwiseAbs().maxCoeff(&worst);
      record["scaled_residual_inf"]=norm;record["worst_balance"]=system.location(worst);record["iteration"]=it;record["continuation_parameter"]=homotopy[stage];if(progress)progress();
      if(progress)std::cout<<"Equilibrium iteration "<<it<<": residual="<<norm<<std::endl;
      if(norm<=tolerance){converged=true;break;}if(it==maxiter)break;
      double continuation=homotopy[stage];
      f+=continuation*(x-system.initial).cwiseQuotient(system.variable_scale);
      if(f.cwiseAbs().maxCoeff()<=tolerance && stage+1<homotopy.size()){previous_lambda=continuation;stage_start=x;++stage;stage_begin=it+1;continue;}
      auto bisect_continuation=[&](){
        if(stage==0 || previous_lambda-continuation<=1e-9)return false;
        double middle=.5*(previous_lambda+continuation);homotopy.insert(homotopy.begin()+stage,middle);x=stage_start;stage_begin=it+1;
        record["continuation_bisections"]=record.value("continuation_bisections",0)+1;return true;
      };
      if(it-stage_begin>=20 && bisect_continuation())continue;
      for(size_t i=0;i<system.count;++i)jac[i][int(i)]+=continuation;
      norm=f.cwiseAbs().maxCoeff();
      anchors=0;
      for(size_t i=0;i<system.count;++i){double largest=0;for(auto &kv:jac[i])largest=std::max(largest,std::abs(kv.second));
        if(largest==0){require(std::abs(f[i])<=tolerance,"No finite stationary balance: "+system.location(i));jac[i][int(i)]=1;++anchors;}
      }
      bool accepted=false;
      for(double damping:{0.,1e-4,.001,.01,.1,1.,10.,100.,1000.}){
        auto matrix=jac;if(damping)for(size_t i=0;i<system.count;++i)matrix[i][int(i)]+=damping;
        Vec delta;
        try {staci_stationary::SparseFactorization factor(matrix);std::vector<double> b(f.size());for(size_t i=0;i<system.count;++i)b[i]=-f[i];auto step=factor.solve(b);delta=Eigen::Map<Vec>(step.data(),step.size());}
        catch(const std::runtime_error &){continue;}
        if(!delta.allFinite())continue;
        delta=delta.cwiseProduct(system.variable_scale);
        for(double alpha=1;alpha>=1./128.;alpha*=.5){
          Vec trial=x+alpha*delta;
          // Projected Newton: a species approaching zero must not throttle
          // every other pipe. Continuation assists root finding; completion
          // always requires the ORIGINAL (unregularized) balances to vanish.
          size_t projected=0;for(size_t i=0;i<system.count;++i)if(trial[i]<0)++projected;
          trial=trial.cwiseMax(0.);
          try {Vec tf=system.residual(trial);tf+=continuation*(trial-system.initial).cwiseQuotient(system.variable_scale);double next=tf.cwiseAbs().maxCoeff();
            if(tf.squaredNorm()<f.squaredNorm()*(1-1e-4*alpha)||next<=tolerance){record["iterations"].push_back({{"iteration",it},{"continuation_parameter",continuation},{"residual",norm},{"next_residual",next},{"line_search_alpha",alpha},{"jacobian_regularization",damping},{"projected_components",projected}});x=std::move(trial);accepted=true;break;}
          }catch(const std::exception &){}
        }
        if(accepted)break;
      }
      if(!accepted && bisect_continuation())continue;
      if(!accepted) {
        // Bound-active Levenberg--Marquardt fallback supplies a descent
        // direction when a projected Newton direction is not a descent one.
        std::vector<Eigen::Triplet<double>> entries;
        for(size_t i=0;i<system.count;++i)for(const auto &kv:jac[i])if(kv.second)entries.emplace_back(i,kv.first,kv.second);
        Eigen::SparseMatrix<double> J(system.count,system.count);J.setFromTriplets(entries.begin(),entries.end());
        Vec gradient=J.transpose()*f;Eigen::SparseMatrix<double> normal=J.transpose()*J;
        std::vector<bool> active(system.count);for(size_t i=0;i<system.count;++i)active[i]=x[i]<=1e-12*system.variable_scale[i] && gradient[i]>0;
        for(double mu:{1e-8,1e-5,.001,.1,10.,1000.}) {
          std::vector<std::map<int,double>> rows(system.count);std::vector<double> b(system.count);
          for(int k=0;k<normal.outerSize();++k)for(Eigen::SparseMatrix<double>::InnerIterator v(normal,k);v;++v)if(!active[v.row()]&&!active[v.col()])rows[v.row()][v.col()]=v.value();
          for(size_t i=0;i<system.count;++i){if(active[i])rows[i][int(i)]=1;else {rows[i][int(i)]+=mu*std::max(1e-8,normal.coeff(i,i));b[i]=-gradient[i];}}
          Vec delta;
          try {staci_stationary::SparseFactorization factor(rows);auto step=factor.solve(b);delta=Eigen::Map<Vec>(step.data(),step.size()).cwiseProduct(system.variable_scale);}
          catch(const std::runtime_error &){continue;}
          if(!delta.allFinite())continue;
          for(double alpha=1;alpha>=1./1024.;alpha*=.5){
            Vec trial=(x+alpha*delta).cwiseMax(0.);
            try {Vec tf=system.residual(trial);tf+=continuation*(trial-system.initial).cwiseQuotient(system.variable_scale);
              if(tf.squaredNorm()<f.squaredNorm()*(1-1e-4*alpha)) {
                record["iterations"].push_back({{"iteration",it},{"continuation_parameter",continuation},{"residual",norm},{"next_residual",tf.cwiseAbs().maxCoeff()},{"line_search_alpha",alpha},{"levenberg_marquardt",mu}});x=std::move(trial);accepted=true;break;
              }
            }catch(const std::exception &){}
          }
          if(accepted)break;
        }
      }
      require(accepted,"Stationary Newton line search failed at "+system.location(worst)+"; equilibrium may not exist, may be non-unique, or require another initial guess");
    }
    require(converged,"Direct equilibrium did not converge within the iteration limit");

    record["unconstrained_rows_anchored_in_last_step"]=anchors;
    record["minimum_concentration"]=x.minCoeff();return x;
}

int run_equilibrium(Config &c,const std::string &filename){
  const auto started=ProfileClock::now();fs::create_directories(c.output);
  for(auto name:{"run.json","result-quality.jsonl"}){auto path=c.output/name;require(!fs::exists(path)||(!fs::equivalent(path,filename)&&!fs::equivalent(path,c.inp)),"Output would overwrite input");}
  fs::remove(c.output/"result-quality.jsonl");
  json record={{"schema_version",4},{"status","started"},{"quality_mode","equilibrium"},{"control",c.raw},{"hydraulic_mode","frozen_initial_state"},{"transport_method","stationary finite-volume balances, shared stationary sparse factorization, damped block Newton"},{"physical_time_steps",0},{"uniqueness","not_certified"},{"stability","not_certified"}};
  auto save=[&](){std::ofstream f(c.output/"run.json");require(bool(f),"Cannot write equilibrium run.json");f<<record.dump(2)<<'\n';};save();
  try {
    c.affine_transport_allowed=false;Engine engine(c);json meta;bool got=false;
    quality_hydraulic_schedule(c.inp.string(),false,0,1,[&](const json &hyd,const json &state){require(!got,"Multiple hydraulic states in equilibrium mode");engine.hydraulics(state);meta={{"quality_schema_version",2},{"quality_mode","equilibrium"},{"species",c.raw["model"]["species"]},{"cell_order","INP from-node to-node"},{"hydraulics",hyd}};got=true;});
    require(got,"No hydraulic state for equilibrium");
    const auto eq=c.raw.value("equilibrium",json::object());
    const int rounds=eq.value("max_refinement_rounds",12);
    record["spatial_grid"]={{"initial_cells",c.ncells},{"adaptive",c.spatial_adaptation},
        {"maximum_cells",c.spatial_max},{"indicator","stationary local two-grid concentration difference with frozen endpoint values"}};
    record["starting_cells_per_pipe"]=json::object();for(const auto &p:c.pipes)record["starting_cells_per_pipe"][p.id]=p.cells.size();
    record["refinement_history"]=json::array();double remap_defect=0;
    record["spatial_checked"]=c.spatial_adaptation;record["spatial_converged"]=c.spatial_adaptation?json(false):json(nullptr);
    auto write_frame=[&](const fs::path &path){json frame=engine.frame();frame["state_kind"]="equilibrium";
      std::ofstream out(path);out<<meta.dump()<<'\n'<<frame.dump()<<'\n';out.close();require(bool(out),"Failed writing equilibrium result");};
    for(int round=0;;++round) {
      record["refinement_round"]=round;
      EquilibriumSystem system(c,engine,round==0);record["unknowns"]=system.count;record["warnings"]=system.warnings;
      Vec x;int preliminary_iterations=0;
      // A refined grid starts from the conservatively prolonged converged state.
      // Try the original balances first, avoiding unnecessary branch-changing anchors.
      try {x=solve_equilibrium(system,record,save,false,20);}
      catch(const std::invalid_argument &) {preliminary_iterations=record.value("iteration",0);record["newton_retry_with_continuation"]=true;x=solve_equilibrium(system,record,save,true);}
      system.assign(x);
      if(!c.spatial_adaptation)break;
      write_frame(c.output/("equilibrium_mesh_"+std::to_string(round)+".jsonl"));
      Config local;local.affine_transport_allowed=false;local.species=c.species;local.storage=c.storage;
      local.model=c.model;local.tankmodel=c.tankmodel;local.numerics=c.numerics;
      local.raw={{"equilibrium",{{"max_iterations",eq.value("max_iterations",100)},{"residual_tolerance",std::min(1e-10,eq.value("residual_tolerance",1e-8))}}}};
      std::vector<size_t> targets(c.pipes.size());std::vector<std::vector<Vec>> predictions(c.pipes.size());size_t predicted=0;json indicators=json::object();size_t marked=0,limited=0,failed=0,total_cells=0;
      double worst=0;std::string worst_pipe;
      for(size_t e=0;e<c.pipes.size();++e) {
        const auto &p=c.pipes[e];const size_t n=p.cells.size(),fine=Engine::finer_grid(n);targets[e]=n;total_cells+=n;
        local.nodes={c.nodes[p.a],c.nodes[p.b]};for(auto &node:local.nodes){node.kind="reservoir";node.demand=0;}
        local.pipes={p};local.pipes[0].a=0;local.pipes[0].b=1;
        local.pipes[0].cells=Engine::regrid(p.cells,fine);
        double error=0;std::string failure;
        try {
          Engine probe_engine(local);
          for(size_t k=0;k<c.species.size();++k)probe_engine.conductance[0][k]=engine.conductance[e][k]*double(fine)/n;
          EquilibriumSystem probe(local,probe_engine,false);json report;
          Vec values;try {values=solve_equilibrium(probe,report,{},false,20);}
          catch(const std::invalid_argument &){values=solve_equilibrium(probe,report,{},true);}
          probe.assign(values);
          auto coarse=Engine::regrid(p.cells,fine);
          for(size_t i=0;i<fine;++i)for(size_t k=0;k<c.species.size();++k){
            double a=local.pipes[0].cells[i][k],b=coarse[i][k];
            double tol=(c.spatial_atols.empty()?c.spatial_atol:c.spatial_atols[k])+c.spatial_rtol*std::max(std::abs(a),std::abs(b));
            error=std::max(error,std::abs(a-b)/tol);
          }
        }catch(const std::exception &ex){error=std::numeric_limits<double>::infinity();failure=ex.what();++failed;}
        if(error>worst){worst=error;worst_pipe=p.id;}
        indicators[p.id]={{"cells",n},{"scaled_error",std::isfinite(error)?json(error):json(nullptr)}};
        if(!failure.empty())indicators[p.id]["probe_failure"]=failure;
        if(error>1){++marked;if(fine<=size_t(c.spatial_max)){targets[e]=fine;if(failure.empty()){predictions[e]=std::move(local.pipes[0].cells);++predicted;}}else ++limited;}
      }
      json pass={{"round",round},{"cells",total_cells},{"unknowns",system.count},{"nonlinear_iterations",record["iteration"].get<int>()+preliminary_iterations},
          {"scaled_residual_inf",record["scaled_residual_inf"]},{"maximum_indicator",std::isfinite(worst)?json(worst):json(nullptr)},
          {"worst_pipe",worst_pipe},{"marked_pipes",marked},{"stationary_predictor_pipes",predicted},{"cell_limit_hits",limited},{"failed_probes",failed}};
      record["refinement_history"].push_back(pass);record["pipe_spatial_indicators"]=indicators;
      record["spatial_converged"]=(marked==0);record["spatial_limit_hits"]=limited;
      record["spatial_indicator_note"]="Local frozen-boundary indicator, not a global concentration-error or stability certificate; verify with tighter tolerances.";
      std::cout<<"Equilibrium spatial round "<<round<<": "<<total_cells<<" cells, "<<marked<<" marked, "<<limited<<" limited, "<<failed<<" failed probes"<<std::endl;save();
      if(marked==0)break;
      bool can_refine=false;for(size_t e=0;e<c.pipes.size();++e)can_refine|=targets[e]>c.pipes[e].cells.size();
      if(round>=rounds || !can_refine){
        record["warnings"].push_back({{"code","EQUILIBRIUM.SPATIAL_LIMIT"},{"message","Stationary balances converged, but the spatial indicator is unresolved at configured refinement limits."}});break;
      }
      for(size_t e=0;e<c.pipes.size();++e){auto &p=c.pipes[e];size_t n=p.cells.size();if(targets[e]==n)continue;
        Vec before=Vec::Zero(c.species.size());for(auto &v:p.cells)before+=v/double(n);
        p.cells=Engine::regrid(p.cells,targets[e]);p.scalar_scratch.resize(targets[e]);
        Vec after=Vec::Zero(c.species.size());for(auto &v:p.cells)after+=v/double(targets[e]);
        remap_defect=std::max(remap_defect,(before-after).cwiseAbs().maxCoeff());
        require((before-after).norm()<=1e-12*(1+before.norm()),"Equilibrium spatial remap conservation failure");
        // The transfer above is conservative. The subsequent local stationary
        // solve is a nonlinear predictor, not part of the remapping operation.
        // Its frozen boundaries are corrected by the next full network solve.
        if(!predictions[e].empty())p.cells=std::move(predictions[e]);
        p.outlet=p.q>=0?p.cells.back():p.cells.front();
        for(size_t k=0;k<c.species.size();++k)engine.conductance[e][k]*=double(targets[e])/n;
      }
      record["spatial_max_mean_remap_defect"]=remap_defect;
    }
    record["final_cells_per_pipe"]=json::object();for(auto &p:c.pipes)record["final_cells_per_pipe"][p.id]=p.cells.size();
    write_frame(c.output/"result-quality.jsonl");
    record["status"]="complete";record["elapsed_seconds"]=std::chrono::duration<double>(ProfileClock::now()-started).count();save();return 0;
  }catch(const std::exception &e){record["status"]="failed";record["error"]=e.what();record["elapsed_seconds"]=std::chrono::duration<double>(ProfileClock::now()-started).count();save();throw diagnostics::Error("QUALITY.EQUILIBRIUM",e.what(),diagnostics::calculation_error);}
}
