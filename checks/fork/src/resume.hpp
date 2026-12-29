// Optional interruption recovery, never needed for a fresh replay.
// Use only in the same private work directory with immutable inputs. The driver
// revalidates all table digests on each invocation, even for a partial restart.
#pragma once
struct SavedBlock {
    int kind,lo,hi;
    unsigned through;
    U first,last;
    double cut,best;
    long length;
    Trace sum;
    unsigned long long endmarker;
};
struct Journal {
    static_assert(is_trivially_copyable_v<SavedBlock>);
    static constexpr unsigned long long stop=0x7511af48296e0a3eULL;
    string path;
    vector<SavedBlock> saved;
    FILE *stream=nullptr;
    int kind,lo,hi;
    Journal(int k,int a,int b):kind(k),lo(a),hi(b){}
    void start(const string &out){
        path="work/progress"+to_string(kind)+".dat";
        if(filesystem::exists(path)){
            FILE *in=fopen(path.c_str(),"rb");assert(in);
            SavedBlock v;
            while(fread(&v,sizeof v,1,in)==1){
                assert(v.endmarker==stop&&v.kind==kind&&v.lo==lo&&v.hi==hi&&v.cut==ceiling10);
                assert(v.sum.count==v.through&&v.through<=hi-lo&&v.best>=ceiling10);
                assert(saved.empty()||(v.best>=saved.back().best&&v.length>=saved.back().length));
                saved.push_back(v);
            }
            assert(!ferror(in)&&feof(in)&&!fclose(in));
        }
        if(saved.empty())nearlog=fopen(out.c_str(),"wb");
        else{
            auto v=saved.back();
            nearlog=fopen(out.c_str(),"r+b");assert(nearlog&&v.length>=0);
            assert(!fseek(nearlog,0,SEEK_END)&&ftell(nearlog)>=v.length);
            assert(!ftruncate(fileno(nearlog),v.length)&&!fseek(nearlog,v.length,SEEK_SET));
            cerr<<"restored blocks "<<saved.size()<<" through "<<v.through<<endl;
        }
        assert(nearlog);
        stream=fopen(path.c_str(),saved.empty()?"wb":"r+b");assert(stream);
        assert(!fseek(stream,saved.size()*sizeof(SavedBlock),SEEK_SET));
    }
    bool read(unsigned block,unsigned through,Trace &z){
        if(block>=saved.size())return false;
        auto &v=saved[block];
        assert(v.through==through&&v.first==support.front()&&v.last==support.back());
        z=v.sum;incumbent.store(v.best);
        return true;
    }
    void add(unsigned through,const Trace &z){
        if(!stream)return;
        assert(nearlog&&!ferror(nearlog)&&!fflush(nearlog));
        SavedBlock v{kind,lo,hi,through,support.front(),support.back(),ceiling10,incumbent.load(),ftell(nearlog),z,stop};
        assert(v.length>=0&&z.count==through);
        assert(fwrite(&v,sizeof v,1,stream)==1&&!fflush(stream));
    }
    void close(){
        if(stream)assert(!fclose(stream)&&!remove(path.c_str()));
    }
};
