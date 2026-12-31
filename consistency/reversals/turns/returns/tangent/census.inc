            I add[6]{},both[6]{},tall[6]{};
            #pragma omp parallel for reduction(+:ok,bad,add,both,tall) schedule(static,4096)
            for(int v=0;v<n;v++)if(proj[v]>=0){
                I s=0,d=0,a2[5]{};
                for(int u:trie[v])if(u>=0){a2[d]=factor(v,u);s+=a2[d++];}
                I z=(Z(s)*G[d]+999999)/1000000;
                bool passed=z<=999800010;
                bool also=tangent(d,a2);
                if(passed)ok[d]++;else bad[d]++;
                if(also)tall[d]++;
                if(also && !passed)add[d]++;
                if(also || passed)both[d]++;
            }
            constexpr I original[]={62868,792,231,721,11922,22318};
            constexpr I gains[]={0,0,108,851,10147,47658};
            for(int j=0;j<=5;j++){
                assert(ok[j]==original[j] && tall[j]==both[j] && add[j]>=gains[j]);
                cout<<"degree "<<j<<" old "<<ok[j]<<" remaining "<<bad[j]<<" tangent "<<tall[j]<<" new "<<add[j]<<" union "<<both[j]<<endl;
            }
        }
        if(k%4==0)cout<<k<<" "<<worst<<" top "<<top<<endl;
        w.swap(z);
    }
}
