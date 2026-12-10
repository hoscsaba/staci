#include "quality_flux_ledger.h"
#include <cassert>
#ifdef NDEBUG
#error "Flux ledger regression requires active assertions in every build configuration"
#endif
int main() {
  QualityFluxLedger ledger(2,2);
  Eigen::VectorXd a(2),b(2);a<<1,2;b<<-3,4;
  ledger.Begin(0);ledger.Stage(0,a,b);
  assert(ledger.Accepted(0).a.isZero());
  ledger.Reject();assert(ledger.CommittedTime()==0);
  ledger.Begin(0);ledger.Stage(0,a,b);ledger.Commit(1);
  assert((ledger.Accepted(0).a-a).norm()==0);
  assert((ledger.Accepted(0).b-b).norm()==0);
  ledger.Begin(1);ledger.Stage(0,100*a,100*b);ledger.Reject();
  assert((ledger.Accepted(0).a-a).norm()==0);
  ledger.Begin(1);ledger.Stage(1,b,a);ledger.Commit(2);
  assert(ledger.CommittedTime()==2 && !ledger.Active());
  bool threw=false;try{ledger.Stage(0,a,b);}catch(const std::logic_error&){threw=true;}
  assert(threw);
  threw=false;try{ledger.Begin(1);}catch(const std::logic_error&){threw=true;}
  assert(threw);
  ledger.Begin(2);ledger.Stage(0,a,b);
  threw=false;try{ledger.Reset();}catch(const std::logic_error&){threw=true;}
  assert(threw && ledger.Active());ledger.Reject();ledger.Reset();
  assert(ledger.CommittedTime()==0 && ledger.Accepted(0).a.isZero() && ledger.Accepted(1).b.isZero());
  ledger.Begin(5);ledger.Stage(0,b,a);ledger.Commit(6);
  assert((ledger.Accepted(0).a-b).norm()==0 && (ledger.Accepted(0).b-a).norm()==0);
}
