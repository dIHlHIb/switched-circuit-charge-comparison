"""Shared exact row arithmetic. Inputs are signed integers after clearing
positive denominators. No device models or circuit identities enter here."""
def minimum_end(start,rate,width=1,den=1,upper=None):
    """Least endpoint for this retained slab. The rate is signed. An optional
    projection upper bound can make the whole piece irrelevant."""
    if den<=0 or width<=0: raise ValueError("invalid progress")
    end=start-((-rate*width)//den)
    if upper is not None and upper<start: end=min(end,upper+1)
    return end

def classify(top,debit,decay=0,links=(),lower=(),collar=1):
    """Return a sufficient alternative and its integer slack.
    top bounds P-K. The rate bound is debit+decay*A.
    A link (j,m,n,cost) bounds n*A[j]-m*A[i], with lower[j] for P[j]-K[j].
    Passing needs a positive link slack or a nonpositive active rate.
    Callers validate their input tables and coverage separately.
    """
    if top<0: return "below",-top
    drift=debit+decay*top
    if decay>=0 and drift<=0: return "flow",-drift
    for j,m,n,cost in links:
        slack=n*(lower[j]-collar)-m*top-cost
        if slack>0 and m>=0 and n>0: return "link",slack
    return "open",-drift
