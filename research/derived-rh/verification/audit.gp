\\ Run with: gp -fq audit.gp
\\ All arithmetic, including the Sturm tests, is over the rationals.

ordinary_seed(b, u, v) = 1 + u*x + v*x^2 + b*u*x^3 + b^2*x^4;

uniform_corners() = {
  my(rho = 1/4096);
  if((1+1/2)^4/(1-1/4) != 27/4 || (1-1/4)^(-4) >= 4 ||
     (1+1/8)^4/(1-1/64) >= 2 || (1-1/64)^(-4) >= 2,
     error("special-value bounds"));
  if(1+2*7/3 > 6 || 1+2*6*7/6 > 15 || 1+2*15*7/16 > 15 ||
     1+2*(9/8)/24 > 9/8, error("marked-sum induction"));
  foreach([[4,10,140,35/512],[64,4,3,3/32]], edge,
    my(b = edge[1], n = edge[2], m = n-1);
    if(edge[3]*(m-1)*b^(2-m) != edge[4] || edge[4] >= 1/10 ||
       b^(-m) > rho || b^(2-n) > 1/4096 || 36*b^2 >= b^n,
       error("uniform corner ", edge)));
  if((1/10+2*rho+1/160)/(1-rho) >= 1/6 || (1-rho)^(-5) >= 17/16 ||
     10/(1-2*rho) > 20 || (17/16)*(1/40+1/10)+20/4096 >= 1/6 ||
     5*rho+1/3 >= 1/2, error("mass-ratio estimates"));
  print("Uniform-bound endpoints and rational error budgets passed.")
};

\\ Check the rank-three reflection with an indeterminate field parameter,
\\ quartic coefficients and lambda. Divide out the common singleton mass v2.
rank_three_identity() = {
  my(b = 't, lam = 'L, p = ordinary_seed(b,'u,'v));
  my(first = p*((1-lam)-b^2*(1-b*lam)*x));
  my(center = -(b^2-1)*lam*x*subst(p,x,b*x)/b);
  my(last = x*(b*lam*(1-x)-(1-b*x))*subst(p,x,b^2*x)/b^2);
  my(half = first+center/2);
  if(half+b^9*x^6*subst(half,x,1/(b^3*x)) != first+center+last,
     error("symbolic rank-three reflection"));
  print("Symbolic rank-three reflection passed.")
};

\\ If r1,r2 are the roots of X^2+a*X+c-2Q, J has roots r1^2,r2^2.
\\ Strip multiplicities and allowed endpoints before the Sturm count.
on_circle(Q, a, c) = {
  my(J = (x+c-2*Q)^2-a^2*x);
  J = J \ gcd(J,deriv(J));
  if(subst(J,x,0) == 0, J = J \ x);
  if(subst(J,x,4*Q) == 0, J = J \ (x-4*Q));
  poldegree(J) == 0 || polsturm(J,[0,4*Q]) == poldegree(J)
};

\\ Sum the weights of individual compositions, indexed by total and last part.
end_weights(b, masses, top) = {
  my(ends = matrix(top, top), parts);
  for(total = 1, top,
    for(mask = 0, 2^(total-1)-1,
      parts = List();
      my(start = 0);
      for(j = 1, total-1,
        if(bittest(mask, j-1), listput(parts, j-start); start = j));
      listput(parts, total-start);
      my(w = prod(j = 1, #parts, masses[parts[j]]));
      w /= prod(j = 2, #parts, 1-b^(parts[j-1]+parts[j]));
      ends[total,parts[#parts]] += w));
  ends
};

\\ Multiply the two composition denominators and the middle zeta denominator
\\ by the common product of 1-b^e*x, e=0,...,n, before doing polynomial division.
all_outputs(b, p, top) = {
  my(last = top-1, values = vector(last), ends);
  my(left = vector(top), right = vector(top), middle = vector(top));
  my(output = vector(top), inner = 1);
  values[1] = subst(p, x, 1)/(b-1);
  for(j = 2, last,
    my(t = 1/b^j);
    values[j] = values[j-1]*subst(p, x, t)/(t*(1-t)*(1-b*t)));
  ends = end_weights(b, values, last);
  left[1] = right[1] = 1;
  for(k = 1, last,
    my(leftden = prod(j = 0, k-1, 1-b^j*x));
    my(rightden = prod(j = 1, k, 1-b^j*x));
    left[k+1] = sum(h = 1, k, -ends[k,h]*b^(k-h)*x*(leftden \ (1-b^(k-h)*x)));
    right[k+1] = sum(h = 1, k, ends[k,h]*(rightden \ (1-b^h*x))));
  for(k = 0, last, middle[k+1] = left[k+1]*subst(p, x, b^k*x)/b^k);
  for(n = 2, top,
    inner *= 1-b^(n-1)*x;
    my(cleared = sum(k = 0, n-1, middle[k+1]*subst(right[n-k], x, b^(k+1)*x)));
    my(qr = divrem(cleared, inner), Q = b^n);
    if(qr[2] != 0, error("uncancelled pole at field/rank ", [b,n]));
    my(c0 = polcoef(qr[1],0));
    if(c0 <= 0, error("constant term at ", [b,n,p]));
    my(normalized = qr[1]/c0);
    my(a = polcoef(normalized,1), c = polcoef(normalized,2));
    if(normalized != ordinary_seed(Q,a,c), error("reciprocity at ", [b,n,p]));
    if(!on_circle(Q,a,c), error("off-circle zero at ", [b,n,p]));
    output[n] = normalized);
  output
};

\\ Recurse backwards over divisors of d. The empty vector is the prefix of 1.
ordered_factors(d) = {
  if(d == 1, return([[]]));
  my(out = List());
  fordiv(d, h, if(h > 1,
    foreach(ordered_factors(d/h), tail, listput(out, concat([h],tail)))));
  Vec(out)
};

run_audit() = {
  my(prefixes = Map(), seeds = Map(), nchk = 0, ninput = 0, trace = 0);
  my(minima = [], exposures = Map());
  foreach([[0,-8,1],[0,8,1],[-5,12,1],[0,9,0],[0,-9,0],[2,11,0],[-5,8,0]], test,
    if(on_circle(4,test[1],test[2]) != test[3], error("Sturm control ", test)));
  for(b = 4, 63,
    for(d = 2, logint(b,2),
      my(q = sqrtnint(b,d));
      if(q^d != b || !isprimepower(q), next);
      foreach(ordered_factors(d), ranks, mapput(prefixes, [q,ranks], b))));
  foreach(Vec(prefixes), key,
    my(q = key[1], ranks = key[2], b = mapget(prefixes,key), row = 0);
    my(tracecap = min(q+1,sqrtint(16*q)));
    for(u = -tracecap, tracecap,
      my(s = 4*q*u^2, lo = sqrtint(s));
      lo += (lo^2 < s);
      for(v = lo-2*q, 2*q+(u^2 \ 4),
        my(field = q, p = ordinary_seed(q,u,v));
        foreach(ranks, n, p = all_outputs(field,p,n)[n]; field = field^n);
        if(field != b, error("wrong effective field at ", key));
        trace = max(trace, abs(polcoef(p,1))/(b+1));
        my(out = all_outputs(b,p,12));
        for(n = 2, 12,
          my(Q = b^n, a = polcoef(out[n],1), c = polcoef(out[n],2));
          my(margins = [a^2-4*c+8*Q,16*Q-a^2,c+2*Q,(c+2*Q)^2-4*Q*a^2]);
          if(!#minima, minima = margins, minima = vector(4,i,min(minima[i],margins[i])));
          nchk++);
        row++));
    if(mapisdefined(seeds,q) && mapget(seeds,q) != row, error("seed count at ", q));
    mapput(seeds,q,row); mapput(exposures,key,row); ninput += row);
  if(trace > 1, error("trace hypothesis fails"));
  print("Base-field/prefix, effective field, candidate count:");
  foreach(Vec(prefixes), key, print(key,"  ",mapget(prefixes,key),"  ",mapget(exposures,key)));
  print("Ordinary seeds by field: ", Mat(seeds));
  print("Base-field/prefix types: ", #prefixes);
  print("Indexed inputs: ", ninput, "; outgoing quartics: ", nchk);
  print("Maximum normalized trace: ", trace, "; minimum margins: ", minima);
  if(ninput != 704 || nchk != 7744 || trace != 9/10 ||
     minima != [545/16,3007/16,95/2,3025/4], error("published totals disagree"));
  print("Full polynomial cancellation, reciprocity, positivity and Sturm counts passed.")
};

iferr(uniform_corners(); rank_three_identity(); run_audit(), E, print(E); quit(1));
quit(0)
