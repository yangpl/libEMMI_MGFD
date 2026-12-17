/* read acquisition file for source and receiver geometry
 *-----------------------------------------------------------------------------
 * Copyright (c) 2026, Pengliang Yang, Laoshan Laboratory, China
 * Copyright (c) 2020, Pengliang Yang, Harbin Institute of Technology, China
 * E-mail: ypl.2100@gmail.com
 * Homepage: https://yangpl.wordpress.com
 *---------------------------------------------------------------------------*/
#include "cstd.h"
#include "acq.h"
#include "emf.h"

/*< grow a single heap array when needed, with overflow checking >*/
static void *grow_array(void *p, int *cap, int need, size_t elem, const char *what)
{
  int newcap;
  void *q;

  if(need <= *cap) return p;
  newcap = (*cap > 0) ? *cap : 256;
  while(newcap < need) {
    if(newcap > INT_MAX/2) err("too many entries while reading %s", what);
    newcap *= 2;
  }
  if((size_t)newcap > ((size_t)-1)/elem)
    err("array too large while reading %s", what);
  q = realloc(p, (size_t)newcap*elem);
  if(q == NULL) err("out of memory while reading %s", what);
  *cap = newcap;
  return q;
}

/*< grow five float arrays that share one capacity counter >*/
static void grow_five(float **a, float **b, float **c, float **d, float **e,
                      int *cap, int need, const char *what)
{
  int newcap;
  size_t nbytes;

  if(need <= *cap) return;
  newcap = (*cap > 0) ? *cap : 256;
  while(newcap < need) {
    if(newcap > INT_MAX/2) err("too many entries while reading %s", what);
    newcap *= 2;
  }
  nbytes = (size_t)newcap*sizeof(float);
  *a = (float*)realloc(*a, nbytes);
  *b = (float*)realloc(*b, nbytes);
  *c = (float*)realloc(*c, nbytes);
  *d = (float*)realloc(*d, nbytes);
  *e = (float*)realloc(*e, nbytes);
  if(*a == NULL || *b == NULL || *c == NULL || *d == NULL || *e == NULL)
    err("out of memory while reading %s", what);
  *cap = newcap;
}

/*< read acquisition file to initialize survey geometry >*/
void acq_init(acq_t *acq, emf_t * emf)
{
  float *src_x1=NULL, *src_x2=NULL, *src_x3=NULL, *src_hd=NULL, *src_pit=NULL;
  float *rec_x1=NULL, *rec_x2=NULL, *rec_x3=NULL, *rec_hd=NULL, *rec_pit=NULL;
  int *rec_idx=NULL;
  int cap_src=0, cap_rec=0, cap_idx=0;
  float x, y, z, hd, pit;
  float x1min, x1max, x2min, x2max, x3min, x3max;
  int isrc, irec, iseof, idx, i;
  char *fsrc, *frec, *fsrcrec;
  FILE *fp=NULL;

  if(iproc==0) printf("---------acq_init ---------\n");
  if(!(getparstring("fsrc", &fsrc))) err("Need fsrc= ");
  /* file to specify all possible source locations */
  if(!(getparstring("frec", &frec))) err("Need frec= ");
  /* file to specify all possible receiver locations */
  if(!(getparstring("fsrcrec", &fsrcrec))) err("Need fsrcrec= ");
  /* file to specify how source and receiver are combined */
  if(!getparfloat("x1min", &acq->x1min)) acq->x1min = emf->ox;
  /* minimum limit of the survey in x direction */
  if(!getparfloat("x1max", &acq->x1max)) acq->x1max = emf->ox+emf->nx*emf->dx;
  /* maximum limit of the survey in x direction */
  if(!getparfloat("x2min", &acq->x2min)) acq->x2min = emf->oy;
  /* minimum limit of the survey in y direction */
  if(!getparfloat("x2max", &acq->x2max)) acq->x2max = emf->oy+emf->ny*emf->dy;
  /* maximum limit of the survey in y direction */
  if(!getparfloat("x3min", &acq->x3min)) acq->x3min = emf->oz;
  /* minimum limit of the survey in z direction */
  if(!getparfloat("x3max", &acq->x3max)) acq->x3max = emf->oz+emf->nz*emf->dz;
  /* maximum limit of the survey in z direction */

  if(emf->ox>acq->x1min || emf->ox + emf->dx*emf->nx < acq->x1max)
    err("x - sources/receivers from acquisition file are out of domain");
  if(emf->oy>acq->x2min || emf->oy + emf->dy*emf->ny < acq->x2max)
    err("y - sources/receivers from acquisition file are out of domain");
  if(emf->oz>acq->x3min || emf->oz + emf->dz*emf->nz < acq->x3max)
    err("z - sources/receivers from acquisition file are out of domain");

  if(!getparint("nsubsrc", &acq->nsubsrc)) acq->nsubsrc = 1;
  /* number of subpoints to represent one source location */
  if(!getparint("nsubrec", &acq->nsubrec)) acq->nsubrec = 1;
  /* number of subpoints to represent one receiver location */
  if(!getparfloat("lensrc", &acq->lensrc)) acq->lensrc = 275.;
  /* length of the source antenna, default = 1 m */
  if(!getparfloat("lenrec", &acq->lenrec)) acq->lenrec = 8.;
  /* length of the receiver antenna, default = 8 m */
  if(fabs(acq->x1max-acq->x1min-emf->dx*emf->nx)>1e-15)
    err("inconsistent input: x1max-x1min!=dx*nx");
  if(fabs(acq->x2max-acq->x2min-emf->dy*emf->ny)>1e-15)
    err("inconsistent input: x2max-x2min!=dy*ny");

  /* acq->shot_idx = alloc1int(nproc); */
  /* nsrc = countparval("shots"); */
  /* if(nsrc>0){ */
  /*   if( nsrc<nproc) err("nproc > number of shot indices! "); */
  /*   getparint("shots", acq->shot_idx);/\* a list of source index separated by comma *\/ */
  /* } */
  /* if(nsrc==0){ */
  /*   for(i=0; i<nproc; i++) acq->shot_idx[i] = i+1;//index starts from 1 */
  /* } */

  /*============================================*/
  /* step 1: read all possible source locations */
  /*============================================*/
  x1min = acq->x1min;
  x1max = acq->x1max;
  x2min = acq->x2min;
  x2max = acq->x2max;
  x3min = acq->x3min;
  x3max = acq->x3max;
  fp = fopen(fsrc,"r");
  if(fp==NULL) err("file fsrc= missing");
  if(fscanf(fp, "%*[^\n]\n") == EOF){
    fclose(fp);
    err("empty source file %s", fsrc);
  }//skip a line at the beginning of the file
  isrc = 0;
  while(1){
    /* (northing,easting,depth)=(y,x,z);   azimuth = heading;  dip=pitch */
    iseof=fscanf(fp,"%f %f %f %f %f %d", &x, &y, &z, &hd, &pit, &idx);
    if(iseof==EOF)
      break;
    if(iseof!=6){
      fclose(fp);
      err("malformed line in source file %s", fsrc);
    }
    grow_five(&src_x1, &src_x2, &src_x3, &src_hd, &src_pit,
              &cap_src, isrc+1, fsrc);
    src_x1[isrc] = x;
    src_x2[isrc] = y;
    src_x3[isrc] = z;
    src_hd[isrc] = hd;
    src_pit[isrc] = pit;

    x1min = MIN(x1min, src_x1[isrc]);
    x1max = MAX(x1max, src_x1[isrc]);
    x2min = MIN(x2min, src_x2[isrc]);
    x2max = MAX(x2max, src_x2[isrc]);
    x3min = MIN(x3min, src_x3[isrc]);
    x3max = MAX(x3max, src_x3[isrc]);

    isrc++;
  }
  acq->nsrc_total = isrc;
  fclose(fp);
  if(acq->nsrc_total <= 0) err("no source locations found in %s", fsrc);
  if(x1min<acq->x1min) err("source location: x<x1min");
  if(x2min<acq->x2min) err("source location: y<x2min");
  if(x3min<acq->x3min) err("source location: z<x3min");
  if(x1max>acq->x1max) err("source location: x>x1max");
  if(x2max>acq->x2max) err("source location: y>x2max");
  if(x3max>acq->x3max) err("source location: z>x3max");

  //set shot_idx, make sure nproc<=nsrc_total (or nrec_total for reciprocity)
  //=========================================
  acq->shot_idx = alloc1int(nproc);
  if(acq->shot_idx == NULL) err("out of memory allocating shot_idx");
  int nshots = countparval("shots");

  if (nshots > 0) {
    if (nshots != nproc) err("shots length (%d) must equal nproc (%d)", nshots,
			     nproc);
    getparint("shots", acq->shot_idx);
  } else {
    if (!emf->reciprocity && nproc > acq->nsrc_total)
      err("nproc=%d > nsrc_total=%d; reduce nproc or provide shots=", nproc,
	  acq->nsrc_total);
    for (i=0; i<nproc; i++) acq->shot_idx[i] = i+1;
  }


  idx = acq->shot_idx[iproc];

  //===========================================================================
  //step 0. establish source-receiver connection table considering reciprocity
  //==========================================================================
  fp = fopen(fsrcrec,"r");
  if(fp==NULL) err("file fsrcrec= missing!");
  if(fscanf(fp, "%*[^\n]\n") == EOF){
    fclose(fp);
    err("empty source-receiver file %s", fsrcrec);
  }//skip a line at the beginning of the file
  i = 0;
  while(1){
    /* (northing,easting,depth)=(y,x,z); azimuth = heading; dip=pitch */
    iseof=fscanf(fp,"%d %d", &isrc, &irec);
    if(iseof==EOF)
      break;
    if(iseof!=2){
      fclose(fp);
      err("malformed line in source-receiver file %s", fsrcrec);
    }
    if(isrc < 1 || isrc > acq->nsrc_total){
      fclose(fp);
      err("source-receiver file %s: source index %d out of range [1,%d]",
          fsrcrec, isrc, acq->nsrc_total);
    }
    if(emf->reciprocity){
      if(irec==idx) {//irec-th common receiver gather
	rec_idx = (int*)grow_array(rec_idx, &cap_idx, i+1, sizeof(int), fsrcrec);
	rec_idx[i] = isrc;//the global source index associated with current receiver
	i++;
      }
    }else{
      if(isrc==idx) {//isrc-th source gather
	rec_idx = (int*)grow_array(rec_idx, &cap_idx, i+1, sizeof(int), fsrcrec);
	rec_idx[i] = irec;//the global receiver index associated with current source
	i++;
      }
    }
  }
  acq->nrec = i;
  fclose(fp);
  if(acq->nrec <= 0){
    if(emf->reciprocity)
      err("source-receiver file %s: no connections for receiver %d (shots entry for this rank)",
          fsrcrec, idx);
    else
      err("source-receiver file %s: no connections for source %d (shots entry for this rank)",
          fsrcrec, idx);
  }


  /*==============================================*/
  /* step 2: read all possible receiver locations */
  /*==============================================*/
  fp = fopen(frec,"r");
  if(fp==NULL) err("file frec= missing");
  if(fscanf(fp, "%*[^\n]\n") == EOF){
    fclose(fp);
    err("empty receiver file %s", frec);
  }//skip a line at the beginning of the file
  irec = 0;
  while(1){
    /* (northing,easting,depth)=(y,x,z);   azimuth = heading;  dip=pitch */
    iseof=fscanf(fp,"%f %f %f %f %f %d", &x, &y, &z, &hd, &pit, &idx);
    if(iseof==EOF)
      break;
    if(iseof!=6){
      fclose(fp);
      err("malformed line in receiver file %s", frec);
    }
    grow_five(&rec_x1, &rec_x2, &rec_x3, &rec_hd, &rec_pit,
              &cap_rec, irec+1, frec);
    rec_x1[irec] = x;
    rec_x2[irec] = y;
    rec_x3[irec] = z;
    rec_hd[irec] = hd;
    rec_pit[irec] = pit;

    x1min = MIN(x1min, rec_x1[irec]);
    x1max = MAX(x1max, rec_x1[irec]);
    x2min = MIN(x2min, rec_x2[irec]);
    x2max = MAX(x2max, rec_x2[irec]);
    x3min = MIN(x3min, rec_x3[irec]);
    x3max = MAX(x3max, rec_x3[irec]);

    irec++;
  }
  acq->nrec_total = irec;
  fclose(fp);
  if(acq->nrec_total <= 0) err("no receiver locations found in %s", frec);
  if(x1min<acq->x1min) err("receiver location: x<x1min");
  if(x2min<acq->x2min) err("receiver location: y<x2min");
  if(x3min<acq->x3min) err("receiver location: z<x3min");
  if(x1max>acq->x1max) err("receiver location: x>x1max");
  if(x2max>acq->x2max) err("receiver location: y>x2max");
  if(x3max>acq->x3max) err("receiver location: z>x3max");

  /* Validate shot and connection indices now that both table sizes are known. */
  for (i=0; i<nproc; i++) {
    int ntot = emf->reciprocity ? acq->nrec_total : acq->nsrc_total;
    if (acq->shot_idx[i] < 1 || acq->shot_idx[i] > ntot)
      err("shots[%d]=%d out of range [1,%d]", i, acq->shot_idx[i], ntot);
  }
  for (irec=0; irec<acq->nrec; irec++) {
    int ntot = emf->reciprocity ? acq->nsrc_total : acq->nrec_total;
    if (rec_idx[irec] < 1 || rec_idx[irec] > ntot)
      err("source-receiver file %s: index %d out of range [1,%d]",
          fsrcrec, rec_idx[irec], ntot);
  }

  //-----------------------------------------------------------
  acq->nsrc = 1; /* assume 1 source per process by default */
  acq->src_x1 = alloc1float(acq->nsrc);
  acq->src_x2 = alloc1float(acq->nsrc);
  acq->src_x3 = alloc1float(acq->nsrc);
  acq->src_azimuth = alloc1float(acq->nsrc);
  acq->src_dip = alloc1float(acq->nsrc);
  for(isrc=0; isrc< acq->nsrc; ++isrc){
    i = acq->shot_idx[iproc]-1;//index starts from 1
    if(emf->reciprocity){
      acq->src_x1[isrc] = rec_x1[i];
      acq->src_x2[isrc] = rec_x2[i];
      acq->src_x3[isrc] = rec_x3[i];
      acq->src_azimuth[isrc] = PI*rec_hd[i]/180.;
      acq->src_dip[isrc] = PI*rec_pit[i]/180.;
    }else{
      acq->src_x1[isrc] = src_x1[i];
      acq->src_x2[isrc] = src_x2[i];
      acq->src_x3[isrc] = src_x3[i];
      acq->src_azimuth[isrc] = PI*src_hd[i]/180.;
      acq->src_dip[isrc] = PI*src_pit[i]/180.;
    }
  }/* end for isrc */

  //-----------------------------------------------------------
  acq->rec_x1 = alloc1float(acq->nrec);
  acq->rec_x2 = alloc1float(acq->nrec);
  acq->rec_x3 = alloc1float(acq->nrec);
  acq->rec_azimuth = alloc1float(acq->nrec);
  acq->rec_dip = alloc1float(acq->nrec);
  for(irec=0; irec<acq->nrec; ++irec){//we always have: acq->nrec <= acq->nrec_total
    //nrec < nrec_total if only inline data are used
    //idx=index of the receivers associated with current source or common receiver gather
    i = rec_idx[irec]-1; //index starts from 1
    if(emf->reciprocity){
      acq->rec_x1[irec] = src_x1[i];
      acq->rec_x2[irec] = src_x2[i];
      acq->rec_x3[irec] = src_x3[i];
      acq->rec_azimuth[irec] = PI*src_hd[i]/180.;
      acq->rec_dip[irec] = PI*src_pit[i]/180.;
    }else{
      acq->rec_x1[irec] = rec_x1[i];
      acq->rec_x2[irec] = rec_x2[i];
      acq->rec_x3[irec] = rec_x3[i];
      acq->rec_azimuth[irec] = PI*rec_hd[i]/180.;
      acq->rec_dip[irec] = PI*rec_pit[i]/180.;
    }

  }/* end for irec */
  if(iproc==0)
    printf("****** isrc=%d nrec=%d, [x,y,z,azimuth,dip]=[%g, %g, %g, %g, %g]\n",
	   acq->shot_idx[iproc], acq->nrec, acq->src_x1[0], acq->src_x2[0],
	   acq->src_x3[0], 180*acq->src_azimuth[0]/PI, 180.*acq->src_dip[0]/PI);
  if(emf->verb){
    printf("lensrc=%g, nsubsrc=%d\n", acq->lensrc, acq->nsubsrc);
    printf("lenrec=%g, nsubrec=%d\n", acq->lenrec, acq->nsubrec);
    printf("original domain [x1min, x1max]=[%g, %g]\n", acq->x1min, acq->x1max);
    printf("original domain [x2min, x2max]=[%g, %g]\n", acq->x2min, acq->x2max);
    printf("original domain [x3min, x3max]=[%g, %g]\n", acq->x3min, acq->x3max);
    printf("nsrc_total=%d\n", acq->nsrc_total);
    printf("nrec_total=%d\n", acq->nrec_total);
  }
  free(src_x1); free(src_x2); free(src_x3); free(src_hd); free(src_pit);
  free(rec_x1); free(rec_x2); free(rec_x3); free(rec_hd); free(rec_pit);
  free(rec_idx);
}

/*< free the allocated variables for acquisition >*/
void acq_free(acq_t *acq)
{
  free1float(acq->src_x1);
  free1float(acq->src_x2);
  free1float(acq->src_x3);
  free1float(acq->src_azimuth);
  free1float(acq->src_dip);

  free1float(acq->rec_x1);
  free1float(acq->rec_x2);
  free1float(acq->rec_x3);
  free1float(acq->rec_azimuth);
  free1float(acq->rec_dip);

  free1int(acq->shot_idx);
}

