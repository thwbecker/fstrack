/* SHahhead.h */
/*	structure for data file header	--	witte, 11 June 85	*/

#define CODESIZE 6
#define CHANSIZE 6
#define STYPESIZE 8
#define COMSIZE 80
#define TYPEMIN 1
#define TYPEMAX 6
#define LOGSIZE 202
#define LOGENT 10
#define NEXTRAS 21
#define NOCALPTS 30

typedef	struct	{
		float	x;
		float	y;
		} vector;

typedef	struct	{
		float	r;
		float	i;
		} complex;

typedef struct  {
		double r;
		double i;
		} d_complex;

typedef	struct	{
		float	xx;
		float	yy;
		float	xy;
		} tensor;

struct	time	{
		short		yr;	/* year		*/
		short		mo;	/* month	*/
		short		day;	/* day		*/
		short		hr;	/* hour		*/
		short		mn;	/* minute	*/
		float		sec;	/* second	*/
		};

struct	calib	{
		complex		pole;	/* pole		*/
		complex		zero;	/* zero		*/
		};

struct	station_info	{
		char		code[6];	/* station code		*/
		char		chan[6];	/* lpz,spn, etc.	*/
		char		stype[8];	/* wwssn,hglp,etc.	*/
		float		slat;		/* station latitude 	*/
		float		slon;		/*    "    longitude 	*/
		float		elev;		/*    "    elevation 	*/
		float		DS;	/* gain	*/
		float		A0;	/* normalization */
		struct	calib	cal[NOCALPTS];	/* calibration info	*/
		};

struct	event_info	{
		float		lat;		/* event latitude	*/
		float		lon;		/*   "   longitude	*/
		float		dep;		/*   "   depth		*/
		struct	time	ot;		/*   "   origin time 	*/
		char		ecomment[80];	/*	comment line	*/
		};

struct	record_info	{
		short		type;	/* data type (int,float,...) 	*/
		long		ndata;	/* number of samples		*/
		float		delta;	/* sampling interval		*/
		float		maxamp;	/* maximum amplitude of record 	*/
		struct	time	abstime;/* start time of record section */
		float		rmin;	/* minimum value of abscissa 	*/
		char		rcomment[80];	/* comment line		*/
		char		log[LOGSIZE]; /* log of data manipulations */
		};

typedef struct {
		struct	station_info	station;	/* station info */
		struct	event_info	event;		/* event info	*/
		struct	record_info	record;		/* record info	*/
		float		extra[NEXTRAS];	/* freebies */
		} ahhed;


#define	FLOAT	1
#define	COMPLEX	2
#define	VECTOR	3
#define	TENSOR	4
#define	DOUBLE	6

#define AHHEADSIZE sizeof(ahhed)

/* prototypes of the routines in SHahio.c */
#include <stdio.h>
int gethead(ahhed *head, FILE *file_pt);
int puthead(ahhed *head, FILE *file_pt);
int size(ahhed *head);
int tohead(int n, FILE *file_pt);
int getdata(ahhed *head, char *array, FILE *file_pt);
int putdata(ahhed *head, char *array, FILE *file_pt);
int putrecord(ahhed *head, char *array, FILE *file_pt);
int getrecord(ahhed *head, char *array, FILE *file_pt);
int getrecord2(ahhed *head, char **array, FILE *file_pt);
int gogethead(int n, ahhed *head, FILE *file_pt);
int gogetrecord(int n, ahhed *head, char *array, FILE *file_pt);
int logger(char *char_pt, ahhed *head_pt);
int out_is_tty(void);
int in_is_tty(void);
char *mkdatspace(ahhed *head);
void get_null_head(ahhed *hed);
void acpy(char *from, char *to, unsigned nbytes);
void ah_error(char *s1, char *s2, int status);
int maxamp(ahhed *head, char *data);
/* in menke_distaz.c */
int menke_distaz(float, float, float, float, float *, float *, float *);
/* the XDR routines need <rpc/xdr.h> to be included first */
#if defined(_TIRPC_XDR_H) || defined(_RPC_XDR_H)
int xdr_gethead(ahhed *head, XDR *xdrs);
int xdr_puthead(ahhed *head, XDR *xdrs);
int xdr_tohead(int n, XDR *xdrs);
int xdr_getdata(ahhed *head, char *array, XDR *xdrs);
int xdr_putdata(ahhed *head, char *array, XDR *xdrs);
int xdr_putrecord(ahhed *head, char *array, XDR *xdrs);
int xdr_getrecord(ahhed *head, char *array, XDR *xdrs);
int xdr_getrecord2(ahhed *head, char **array, XDR *xdrs);
int xdr_gogethead(int n, ahhed *head, XDR *xdrs);
int xdr_gogetrecord(int n, ahhed *head, char *array, XDR *xdrs);
int xdr_ahhead(XDR *xdrsp, ahhed *ahheadp);
#endif
