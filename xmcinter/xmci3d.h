//float Volume(float, float); 
//float Volsh(float, float);
//void get3Dvols(int, float*,float*);
void threedee(struct env_struct*, struct data_struct*);
void readz(struct env_struct*, struct data_struct*);
void plot3dfits(struct env_struct*, float*, char*);
void plot3dlum(struct env_struct*, struct data_struct*, int);
float gauss3d(float, float, float, float, float, float, float);
void get3dsubgrid(float,float,float,float,float,float,float,float,int,int,int,int*,int*,int*,int*,int*,int*);
float compuvstat(float*, float*, float*, float*, 
		 float*, float*, float*,
		 float*, float*, float*,
		 int, int, int,
		 int, int, int,
		 int, int, int);
int gradients(float*, float*, float*, float*, int, int, int,
	      int, int, int, float);
int divgrad(float*, float*, float*, float*, int, int, int, float);
void radial(struct env_struct*, float*, char*, float,
	    int,int,int,int);
int divdeltaover(float*, float*, float*, float*, float*, int, int, int, float);
