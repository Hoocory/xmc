void sort(n,ra)
unsigned long n;
unsigned long *ra;
{
	unsigned long l,j,ir,i;
	unsigned long rra;

	l=((n) >> 1)+1;
	ir=(n);
	for (;;) {
		if (l > 1)
			rra=*(ra+(--l)-1);
		else {
			rra=*(ra+ir-1);
			*(ra+ir-1)=*(ra+1-1);
			if (--ir == 1) {
				*(ra+1-1)=rra;
				return;
			}
		}
		i=l;
		j=l << 1;
		while (j <= ir) {
			if (j < ir && *(ra+j-1) < *(ra+j+1-1)) ++j;
			if (rra < *(ra+j-1)) {
				*(ra+i-1)=*(ra+j-1);
				j += (i=j);
			}
			else j=ir+1;
		}
		*(ra+i-1)=rra;
	}
}
