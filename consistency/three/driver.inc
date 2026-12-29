int main(int argc,char**argv) {
    ios::sync_with_stdio(false);
    assert(argc==3);
    int memory=12,ex=1;
    words(memory,ex);complete_automaton();
    auto id=project(trie);
    int n=1+*max_element(id.begin(),id.end());
    check_projection(id,argv[1],n);
    cerr<<"projection verified "<<n<<endl;
    vector<Row>M(n);
    for(int i=0;i<(int)id.size();i++){
        Row r=trie[i];
        for(int& j:r)if(j>=0)j=id[j];
        M[id[i]]=r;
    }
    vector<Estimate>A(n,{.3,1}),B(n);
    double rho=1;
    for(int it=1;it<=62;it++){
        double mx=0;
        #pragma omp parallel for reduction(max:mx)
        for(int i=0;i<n;i++){
            double f=1,s=0;
            for(int j:M[i])if(j>=0){f*=1+A[j].R;s+=A[j].v;}
            B[i]={.44*A[i].R+.56/f,s/(1+f)};mx=max(mx,B[i].v);
        }
        #pragma omp parallel for
        for(int i=0;i<n;i++)B[i].v/=mx;
        A.swap(B);rho=mx;
    }
    cout<<setprecision(13)<<"memory "<<memory<<" extra "<<ex<<" full diagnostic "<<rho<<" seed "<<A[1].R<<" "<<A[1].v<<endl;
    vector<Row>().swap(M);vector<Estimate>().swap(B);
    go(trie,id,A,rho,argv[2]);
}
