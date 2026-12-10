#pragma once
#include <Eigen/Dense>
#include <stdexcept>
#include <vector>

// Signed species amounts entering each pipe at its two endpoints. The node
// side receives the exact opposite amount. Trial amounts are never published.
class QualityFluxLedger {
public:
  struct Entry { Eigen::VectorXd a, b; };
  QualityFluxLedger(size_t pipes, size_t species) {
    for(size_t p=0;p<pipes;++p) {
      Entry zero{Eigen::VectorXd::Zero(species),Eigen::VectorXd::Zero(species)};
      accepted_.push_back(zero); pending_.push_back(zero);
    }
  }
  // Start a fresh component window while retaining all species buffers. Only
  // component-local ledgers use this; the network ledger stays cumulative.
  void Reset() {
    if(active_) throw std::logic_error("Cannot reset an active flux transaction");
    for(auto &entry:accepted_){entry.a.setZero();entry.b.setZero();}
    ClearPending();start_=0;committed_time_=0;
  }
  void Begin(double start) {
    if(active_) throw std::logic_error("Flux transaction already active");
    if(start < committed_time_) throw std::logic_error("Flux history cannot move backwards");
    active_=true; start_=start; ClearPending();
  }
  void Stage(size_t pipe,const Eigen::VectorXd &a,const Eigen::VectorXd &b) {
    if(!active_) throw std::logic_error("Flux transfer outside transaction");
    auto &entry=pending_.at(pipe);
    if(a.size()!=entry.a.size() || b.size()!=entry.b.size() || !a.allFinite() || !b.allFinite())
      throw std::invalid_argument("Invalid species flux transfer");
    entry.a+=a;entry.b+=b;
  }
  void Reject() {
    if(!active_) throw std::logic_error("No flux transaction to reject");
    ClearPending();active_=false;
  }
  void Commit(double end) {
    if(!active_ || !(end>=start_)) throw std::logic_error("Invalid flux commit interval");
    for(size_t p=0;p<accepted_.size();++p) {
      accepted_[p].a+=pending_[p].a;accepted_[p].b+=pending_[p].b;
    }
    committed_time_=end;ClearPending();active_=false;
  }
  const Entry &Accepted(size_t pipe) const {return accepted_.at(pipe);}
  double CommittedTime() const {return committed_time_;}
  bool Active() const {return active_;}
private:
  void ClearPending(){for(auto &entry:pending_){entry.a.setZero();entry.b.setZero();}}
  std::vector<Entry> accepted_,pending_;
  bool active_=false;
  double start_=0,committed_time_=0;
};
