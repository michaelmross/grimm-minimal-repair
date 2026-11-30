\\ Check the prime gaps containing 2^j for 2 <= j <= 1345.
\\ Run with: gp -fq verify_power_two.gp

default(parisizemax, 536870912);

check_bracket(j) = {
  my(center = 2^j, left = precprime(center - 1), right = nextprime(center + 1));
  my(width, row_count, diameter, cofactors, largest, seen, first, smooth_count = 0);

  while(!isprime(left), left = precprime(left - 1));
  while(!isprime(right), right = nextprime(right + 1));
  width = right - left;
  if(!(left < center && center < right && width <= 6458),
    error("bracket bound failed at exponent ", j, ", width ", width));

  row_count = width - 1;
  diameter = width - 2;
  cofactors = vector(row_count, i, left + i);
  largest = vector(row_count);
  seen = vector(diameter);
  forprime(p = 2, diameter,
    first = 1 + ((-left - 1) % p);
    forstep(i = first, row_count, p,
      while(cofactors[i] % p == 0, cofactors[i] /= p);
      largest[i] = p
    )
  );
  for(i = 1, row_count,
    if(cofactors[i] == 1,
      if(seen[largest[i]],
        error("repeated largest prime ", largest[i], " at exponent ", j,
              " on ", left + seen[largest[i]], " and ", left + i));
      seen[largest[i]] = i;
      smooth_count++
    )
  );
  return([width, smooth_count]);
};

verify_all() = {
  my(result, widest = 0, total_smooth = 0);
  for(j = 2, 1345,
    result = check_bracket(j);
    widest = max(widest, result[1]);
    total_smooth += result[2];
    if(j % 100 == 0, print("Verified through exponent ", j))
  );
  print("PASS: 1344 brackets. Largest width ", widest,
        ". Diameter-smooth rows ", total_smooth, ". No repeated largest prime factor.");
};

iferr(verify_all(), failure, print("FAIL: ", failure); quit(1));
quit(0);
