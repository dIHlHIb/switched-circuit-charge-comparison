// Transport adapter: each block of rows must be acknowledged by the checker before the next is computed.
#include <iostream>
#include <stdexcept>
struct BlockStream {
    bool active=false;
    template<class T> BlockStream& operator<<(T x){std::cout<<x;return *this;}
    bool is_open(){return active;}
    void open(const char*){active=true;}
    void flush(){
        std::cout.flush();
        if(std::cin.get()!='+')throw std::runtime_error("row checker");
    }
    bool good()const{return std::cout.good();}
    explicit operator bool()const{return good();}
};
inline void pace(){}
