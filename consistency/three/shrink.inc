// Propose smaller classes, verify equality of all child multisets and then contract.
void shrink_graph(vector<Row>& g){
    auto id=project(g);
    assert(id[0]==0);
    int next=0;
    for(int k=0;k<int(g.size());k++)if(id[k]==next){
        Row row=g[k];
        for(int& i:row)if(i>=0)i=id[i];
        g[next++]=row;
    }
    assert(next==1+*max_element(id.begin(),id.end()));
    g.resize(next);g.shrink_to_fit();
    cout<<"projected "<<g.size()<<endl;
}
