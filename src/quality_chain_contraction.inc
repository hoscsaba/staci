// Transport-only contraction. Hydraulic identities and schedules remain original.
// Included inside this translation unit's anonymous namespace after Engine.
struct TransportChains {
  struct Part {
    std::string id, a, b;
    double offset=0, length=0, sign=1, flow=0;
    Vec initial;
  };
  Config &c;
  std::vector<std::vector<size_t>> incident;
  std::vector<bool> eligible;
  std::map<size_t,std::vector<Part>> chains;
  size_t original_pipes,original_nodes,screened=0,rejected_hydraulics=0;
  double max_flow_mismatch=0;
  std::string reason;
  explicit TransportChains(Config &config):c(config),original_pipes(c.pipes.size()),original_nodes(c.nodes.size()) {
    eligible.assign(c.nodes.size(),false);incident.resize(c.nodes.size());
    if(const char *flag=std::getenv("STACI_REFERENCE_CHAINS");flag && std::string(flag)=="1") {reason="reference_switch";return;}
    // Internal-face ledgers can be recovered exactly by inventory differences
    // only in conservative transport coordinates. Unsupported chemistry stays
    // on the uncontracted solver; never silently approximate its source terms.
    double a=0,b=0,ta=0,tb=0;
    bool affine=c.model->ScalarAffine(a,b) && c.tankmodel->ScalarAffine(ta,tb) &&
      a==ta && b==tb && std::abs(a)*c.horizon<=20;
    for(const auto &p:c.pipes)if(!p.parameters.empty())affine=false;
    if(c.reactive && !affine) {reason="non_affine_reaction";return;}
    if(std::any_of(c.storage.begin(),c.storage.end(),[](const auto &s){return s!="water_volume";})) {
      reason="non_water_storage";return;
    }
    auto upper=[](std::string value){for(char &ch:value)ch=char(std::toupper(static_cast<unsigned char>(ch)));return value;};
    EpanetReader reader(c.inp.string(),c.eps);const auto &sections=reader.sections();
    std::set<std::string> blocked_nodes,blocked_pipes;
    std::map<std::string,std::vector<std::string>> pipe_rows;
    for(const auto &section:{"CONTROLS","RULES"})if(auto it=sections.find(section);it!=sections.end())
      for(const auto &row:it->second)for(const auto &token:row.fields){blocked_nodes.insert(token);blocked_pipes.insert(token);}
    for(const auto &section:{"EMITTERS","SOURCES","QUALITY"})if(auto it=sections.find(section);it!=sections.end())
      for(const auto &row:it->second)if(!row.fields.empty())blocked_nodes.insert(row.fields[0]);
    for(const auto &section:{"JUNCTIONS","DEMANDS"})if(auto it=sections.find(section);it!=sections.end())
      for(const auto &row:it->second) {
        size_t k=std::string(section)=="JUNCTIONS"?2:1;
        if(row.fields.size()>k && std::stod(row.fields[k])!=0)blocked_nodes.insert(row.fields[0]);
      }
    // Even apparently redundant overrides are explicit observation/physics points.
    for(const auto &key:{"node_initial_conditions","pipe_overrides"})if(c.raw.contains(key))
      for(auto it=c.raw[key].begin();it!=c.raw[key].end();++it)
        (std::string(key)=="pipe_overrides"?blocked_pipes:blocked_nodes).insert(it.key());
    for(const auto &b:c.boundaries)blocked_nodes.insert(c.nodes[b.node].id);
    if(auto it=sections.find("STATUS");it!=sections.end())for(const auto &row:it->second)
      if(!row.fields.empty())blocked_pipes.insert(row.fields[0]);
    if(auto it=sections.find("REACTIONS");it!=sections.end())for(const auto &row:it->second)
      if(row.fields.size()>1 && (upper(row.fields[0])=="BULK" || upper(row.fields[0])=="WALL"))blocked_pipes.insert(row.fields[1]);
    if(auto it=sections.find("PIPES");it!=sections.end())for(const auto &row:it->second) {
      pipe_rows[row.fields[0]]=row.fields;
      if(row.fields.size()<7 || std::stod(row.fields[6])!=0 ||
         (row.fields.size()>7 && upper(row.fields[7])!="OPEN"))blocked_pipes.insert(row.fields[0]);
    }
    for(size_t p=0;p<c.pipes.size();++p)for(auto n:{c.pipes[p].a,c.pipes[p].b})incident[n].push_back(p);
    for(const auto &l:c.links){blocked_nodes.insert(c.nodes[l.a].id);blocked_nodes.insert(c.nodes[l.b].id);}
    for(size_t n=0;n<c.nodes.size();++n) {
      if(c.nodes[n].kind!="junction" || incident[n].size()!=2 || blocked_nodes.count(c.nodes[n].id))continue;
      const auto &p=c.pipes[incident[n][0]],&q=c.pipes[incident[n][1]];
      if(p.a==p.b || q.a==q.b || blocked_pipes.count(p.id) || blocked_pipes.count(q.id))continue;
      if(p.diameter!=q.diameter || std::stod(pipe_rows.at(p.id).at(5))!=std::stod(pipe_rows.at(q.id).at(5)))continue;
      if(p.parameters!=q.parameters || (p.cells.front()-q.cells.front()).squaredNorm()!=0)continue;
      eligible[n]=true;++screened;
    }
  }
  bool needs_inspection() const {return screened!=0;}
  static double flow(const json &h) {
    return h.at("enabled").get<bool>()?h.value("transport_flow_m3s",h.at("flow_m3s").get<double>()):0;
  }
  void inspect(const json &state) {
    require(state.at("converged").get<bool>(),"Hydraulic state did not converge; quality stopped");
    for(size_t n=0;n<eligible.size();++n)if(eligible[n]) {
      const auto &p=c.pipes[incident[n][0]],&q=c.pipes[incident[n][1]];
      const auto &hp=state.at("links").at(p.id),&hq=state.at("links").at(q.id);
      double u=flow(hp)*(p.b==n?1:-1),v=flow(hq)*(q.a==n?1:-1);
      double mismatch=std::abs(u-v);max_flow_mismatch=std::max(max_flow_mismatch,mismatch);
      if(!hp.at("enabled").get<bool>() || !hq.at("enabled").get<bool>() ||
         state.at("nodes").at(c.nodes[n].id).at("demand_m3s").get<double>()!=0 ||
         mismatch>1e-10+1e-8*std::max(std::abs(u),std::abs(v)) ||
         (u>0)!=(v>0) || (u<0)!=(v<0)) {
        eligible[n]=false;++rejected_hydraulics;
      }
    }
  }
  void build() {
    std::vector<bool> visited(c.pipes.size(),false),removed(c.nodes.size(),false);
    std::vector<Pipe> result;
    auto single=[&](size_t e){visited[e]=true;result.push_back(c.pipes[e]);};
    for(size_t seed=0;seed<c.pipes.size();++seed)if(!visited[seed]) {
      size_t start=c.pipes[seed].a,e=seed;
      std::set<size_t> seen;
      // Walk backwards to an endpoint. Pure cycles have no removable endpoint.
      while(eligible[start] && seen.insert(e).second) {
        auto next=incident[start][0]==e?incident[start][1]:incident[start][0];
        start=c.pipes[next].a==start?c.pipes[next].b:c.pipes[next].a;e=next;
      }
      if(eligible[start]) {single(seed);continue;}
      std::vector<Part> parts;size_t node=start;double length=0;
      for(;;) {
        const auto &p=c.pipes[e];double sign=p.a==node?1:-1;
        parts.push_back({p.id,c.nodes[p.a].id,c.nodes[p.b].id,length,p.length,sign,0,p.cells.front()});
        visited[e]=true;length+=p.length;node=sign>0?p.b:p.a;
        if(!eligible[node])break;
        removed[node]=true;e=incident[node][0]==e?incident[node][1]:incident[node][0];
      }
      if(start==node) {
        // A loop returning to the same retained junction is not a series chain.
        for(const auto &part:parts) {
          const auto &original=c.pipes[c.pi.at(part.id)];
          removed[original.a]=false;removed[original.b]=false;result.push_back(original);
        }
        continue;
      }
      if(parts.size()==1) {result.push_back(c.pipes[c.pi.at(parts[0].id)]);continue;}
      // Canonical endpoint order makes contraction invariant under reversal of
      // arbitrary original INP pipe orientations.
      if(c.nodes[node].id<c.nodes[start].id) {
        std::swap(start,node);std::reverse(parts.begin(),parts.end());double offset=0;
        for(auto &part:parts){part.sign=-part.sign;part.offset=offset;offset+=part.length;}
      }
      Pipe p=c.pipes[c.pi.at(parts.front().id)];p.a=start;p.b=node;
      p.length=length;p.volume=p.area*length;p.hydraulic_sign=parts.front().sign;
      chains[result.size()]=std::move(parts);result.push_back(std::move(p));
    }
    c.pipes=std::move(result);
    std::vector<size_t> remap(c.nodes.size());std::vector<Node> nodes;
    for(size_t n=0;n<c.nodes.size();++n)if(!removed[n]) {remap[n]=nodes.size();nodes.push_back(c.nodes[n]);}
    c.nodes=std::move(nodes);c.ni.clear();c.pi.clear();
    for(size_t n=0;n<c.nodes.size();++n)c.ni[c.nodes[n].id]=n;
    for(size_t e=0;e<c.pipes.size();++e){auto &p=c.pipes[e];p.a=remap[p.a];p.b=remap[p.b];c.pi[p.id]=e;}
    for(auto &l:c.links){l.a=remap[l.a];l.b=remap[l.b];}
    for(auto &b:c.boundaries)b.node=remap[b.node];
  }
  void update(const json &state) {
    for(auto &[e,parts]:chains)for(auto &p:parts)p.flow=flow(state.at("links").at(p.id));
  }
  static Vec interval(const Pipe &p,double left,double right) {
    Vec mean=Vec::Zero(p.cells.front().size());double dx=p.length/p.cells.size();
    size_t first=std::min(p.cells.size()-1,size_t(std::max(0.,std::floor(left/dx))));
    for(size_t k=first;k<p.cells.size() && k*dx<right;++k) {
      double overlap=std::max(0.,std::min(right,(k+1)*dx)-std::max(left,k*dx));
      mean+=overlap/(right-left)*p.cells[k];
    }
    return mean;
  }
  json frame(const Engine &engine) const {
    json f=engine.frame();
    for(const auto &[e,parts]:chains) {
      const auto &p=c.pipes[e];f["links"].erase(p.id);
      double dx=p.length/p.cells.size();
      for(const auto &part:parts) {
        // Uniform output cells on each ORIGINAL pipe; exact overlap integration
        // preserves its inventory even when original faces cut internal cells.
        size_t count=std::max(size_t(1),size_t(std::ceil(part.length/dx)));
        json cells=json::array(),values=json::object();Vec mean=Vec::Zero(c.species.size());
        for(size_t k=0;k<count;++k) {
          size_t j=part.sign>0?k:count-1-k;
          Vec value=interval(p,part.offset+part.length*j/count,part.offset+part.length*(j+1)/count);
          mean+=value/double(count);std::vector<double> out;
          for(size_t s=0;s<c.species.size();++s)out.push_back(engine.physical_value(value[s],engine.time));
          cells.push_back(out);
        }
        for(size_t s=0;s<c.species.size();++s)values[c.species[s].name]=engine.physical_value(mean[s],engine.time);
        f["links"][part.id]={{"mean",values},{"cells",cells},{"cell_length_m",part.length/count},
          {"flow_m3s",part.flow},{"transport_flow_m3s",c.advection?part.flow:0},{"local_steps",p.steps}};
        if(&part!=&parts.back()) {
          double x=part.offset+part.length;
          Vec value;
          if(c.dispersion) {
            // Linear interpolation between neighbouring cell centres at a
            // virtual junction; pure advection uses the upwind trace instead.
            double z=x/dx-.5;size_t i=size_t(std::max(0.,std::floor(z)));
            i=std::min(i,p.cells.size()-1);size_t j=std::min(i+1,p.cells.size()-1);
            double w=std::clamp(z-double(i),0.,1.);value=(1-w)*p.cells[i]+w*p.cells[j];
          } else {
            double z=x/dx;size_t i=size_t(std::max(0.,p.q>=0?std::ceil(z)-1:std::floor(z)));
            value=p.cells[std::min(i,p.cells.size()-1)];
          }
          auto &node=f["nodes"][part.sign>0?part.b:part.a];node=json::object();
          for(size_t s=0;s<c.species.size();++s)node[c.species[s].name]=engine.physical_value(value[s],engine.time);
        }
      }
    }
    return f;
  }
  void restore_record(json &record,const Engine &engine) const {
    double maximum_balance_residual=0;
    for(const auto &[e,parts]:chains) {
      const auto &p=c.pipes[e];Vec left=engine.flux_ledger.Accepted(e).a;
      for(size_t i=0;i<parts.size();++i) {
        const auto &part=parts[i];Vec delta=p.area*part.length*(interval(p,part.offset,part.offset+part.length)-part.initial);
        Vec right=delta-left;
        // Preserve the actual chain-end transfer exactly; the residual is only
        // floating point inventory roundoff, not an inferred reaction source.
        if(i+1==parts.size()) {
          const auto &actual=engine.flux_ledger.Accepted(e).b;
          double residual=(right-actual).cwiseAbs().maxCoeff();
          maximum_balance_residual=std::max(maximum_balance_residual,residual);
          require(residual<=1e-8*(1+right.norm()+actual.norm()),"Contracted chain inventory balance failure: "+p.id);
          right=actual;
        }
        const Vec &a=part.sign>0?left:right,&b=part.sign>0?right:left;
        record["material_transfer"][part.id]={{"into_pipe_at_from",std::vector<double>(a.data(),a.data()+a.size())},
          {"into_pipe_at_to",std::vector<double>(b.data(),b.data()+b.size())}};
        record["pipe_steps"][part.id]=p.steps;left=-right;
      }
    }
    size_t steps=0;for(const auto &p:c.pipes)steps+=p.steps;
    record["transport_contraction"]={{"original_pipes",original_pipes},{"transport_pipes",c.pipes.size()},
      {"original_nodes",original_nodes},{"transport_nodes",c.nodes.size()},{"chains",chains.size()},
      {"candidate_junctions",screened},{"hydraulic_exclusions",rejected_hydraulics},
      {"maximum_screened_flow_mismatch_m3s",max_flow_mismatch},{"fallback_reason",reason},
      {"accepted_transport_pipe_steps",steps},{"original_output_restored",true},
      {"maximum_chain_inventory_residual",maximum_balance_residual},
      {"internal_face_ledger","conservative inventory reconstruction in transport coordinates"}};
  }
};
