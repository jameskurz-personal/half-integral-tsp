    // Odd order, ZT only. Reuse Z colourings at the lifted root to try
    // T laws at the other roots. Keep the original T retry loop below.
    if(odd&&wZ&&!wO&&wT){
      int pv[32];for(int i=0;i<n;i++)pv[i]=i;
      for(int i=n-1;i>0;i--)swap(pv[i],pv[rnd()%(i+1)]);
      for(int i=0;i<n;i++){
        int r=pv[i];
        for(int p=0;p<3;p++)if(prep(1,&r,&p)){
          for(int t=0;t<60&&!done_[r][p];t++){
            NCOL++;if(!colour())break;
            tryR(r,p,-1,0);
            if(t==0&&ndone<4*n+3*i+p+1){
              unsigned lc=0;for(int k=0;k<4;k++)lc|=1u<<col[inc[r][k]];
              tryT(r,p,lc);
            }
          }
        }
      }
      wZ=false;
    }
