struct bin_struct{
  float xc;
  float yc;
  float Ec;
  float xw;
  float yw;
  float Ew;
  int cut;
  struct bin_struct *child1;
  struct bin_struct *child2;
  int num;
  int nphot;
};


void makebins(float*, float*, float*, unsigned long,
			    struct bin_struct*, 
	      int, int, long*, float*, float*, float*);

int findbin(float, float, float, struct bin_struct*);
int findbin2(float, float, float, struct bin_struct*);

int countbins(struct bin_struct*, int*);
