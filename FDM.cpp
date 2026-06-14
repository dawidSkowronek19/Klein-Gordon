#include <iostream>
#include <vector>
#include <fstream>
#include <cstdlib>
#include <ctime> 
#include <algorithm>
#include <string>
#include <cmath>
#include <random>
#include <omp.h>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <queue>
#include <atomic>
#include <filesystem>

const double m =1.0;
const double c =0.4;
const double h=1.0;
const double mi =1.0;
const double omega =1.0;
const double k=1.0;
const double damppingCoef=5;

const double Delta = 0.005;
const double dt =0.0005;
const double tMax=15.0;
int saveStep =50;


const int nX =1000;
const int nY=1000;
const double smearing2=0.1*(nX+nY)/2.0;
//====================================== BINARY SAVING LOGIC ===================

struct SaveTask {
    int frame;
    std::vector<double> data;
};

std::queue<SaveTask> saveQueue;
std::mutex queueMutex;
std::condition_variable cv;
std::atomic<bool> done(false);

void saveWorker(int threadId) {
    while (true) {
        SaveTask task;
        {
            std::unique_lock<std::mutex> lock(queueMutex);
            cv.wait(lock, [] { return !saveQueue.empty() || done; });
            
            if (saveQueue.empty() && done) break;
            
            task = std::move(saveQueue.front());
            saveQueue.pop();
        }

        std::string filename = "./data/u_" + std::to_string(task.frame) + ".bin";
        std::ofstream file(filename, std::ios::binary);
        if (file.is_open()) {
            file.write(reinterpret_cast<const char*>(task.data.data()), task.data.size() * sizeof(double));
            file.close();
        }
    }
}

//=============================== FIELD SOLVER ============================

int convertToL(int i, int j)
{
    return i + j*nX;
}

double nonLinearCoef(double u)
{
    return 20.0*(u*u*u -u);
}
void FIELD(const std::vector<double>&u, std::vector<double>&u_old, double t)
{
    int size=nX*nY;
    #pragma omp parallel for 
    for (int j = 1; j < nY-1; j++) 
    {
        for (int i = 1; i < nX - 1; i++) 
        {
            int l = i + j * nX;
            double damping = (1.0/t)*damppingCoef * (u[l] - u_old[l]) / dt;
            u_old[l]= 2.0*u[l] - u_old[l] + dt*dt* (-damping-nonLinearCoef(u[l])+(c*c*(u[l+1]+u[l-1]+u[l+nX]+u[l-nX]-4.0*u[l])/(Delta*Delta)));
        }
    }

    for (int i=1; i<nX-1; i++) 
    {
        int l = i; //j=0
        double damping = (1.0/t)*damppingCoef * (u[l] - u_old[l]) / dt;
        u_old[l]= 2.0*u[l] - u_old[l] + dt*dt* (-damping-nonLinearCoef(u[l])+(c*c*(u[l+1]+u[l-1]+u[l+nX]+u[l+nX*(nY-1)]-4.0*u[l])/(Delta*Delta)));
        l=i+nX*(nY-1);//j=nY-1
        damping = (1.0/t)*damppingCoef * (u[l] - u_old[l]) / dt;
        u_old[l]= 2.0*u[l] - u_old[l] + dt*dt* (-damping-nonLinearCoef(u[l])+(c*c*(u[l+1]+u[l-1]+u[i]+u[l-nX]-4.0*u[l])/(Delta*Delta)));
    }

    for (int j=1; j<nY-1; j++) 
    {
        int l = j*nX; //i=0
        double damping = (1.0/t)*damppingCoef * (u[l] - u_old[l]) / dt;
        u_old[l]= 2.0*u[l] - u_old[l] + dt*dt* (-damping-nonLinearCoef(u[l])+(c*c*(u[l+1]+u[nX-1+l]+u[l+nX]+u[l-nX]-4.0*u[l])/(Delta*Delta)));
        l=nX-1+nX*j;//i=nX-1
        damping = (1.0/t)*damppingCoef* (u[l] - u_old[l]) / dt;
        u_old[l]= 2.0*u[l] - u_old[l] + dt*dt* (-damping-nonLinearCoef(u[l])+(c*c*(u[l-(nX-1)]+u[l-1]+u[l+nX]+u[l-nX]-4.0*u[l])/(Delta*Delta)));
    }
}
double domainWallsSurface(const std::vector<double> &u)
{
    int Surface=0;
    for (int j=0; j<nY; j++)
    {
        for (int i=0; i<nX; i++)
        {
            int l = i + nX*j;
            if (fabs(u[l])<1e-4)
            {
                Surface++;;
            }
        }
    }
    return Surface*Delta*Delta;
}
void print(int frame, const std::vector<double>& u_old)
{
    std::string filename = "./data/u_"+std::to_string(frame)+".dat";
    std::ofstream file(filename);
        for (int l = 0; l<nX*nY; l++)
        {
            int j = floor(l);
            int i = l -j*nX;
            file << i*Delta<<" "<<j*Delta<<" "<<u_old[l]<<"\n";
        }
        file.close();
}

int main()
{
    omp_set_num_threads(16);
    std::thread writer1(saveWorker, 1);
    std::thread writer2(saveWorker, 2);


    std::srand(static_cast<unsigned int>(std::time(nullptr)));
    std::vector<double> u(nX*nY,0.0);
    std::vector<double> u_old(nX*nY,0.0);
    std::vector<double> tmp(nX*nY,0.0);
    std::mt19937 gen(44);
    std::uniform_real_distribution<> dis(-1, 1);
    std::vector<double> domainWall;


    if (!std::filesystem::exists("./data")) 
    {
    std::filesystem::create_directory("./data");
    }

    for (int j = 1; j < nY - 1; j++) 
    {
        for (int i = 1; i < nX - 1; i++) 
        {
            int l = i + j * nX;
            u[l]=dis(gen);
        }
    }

    std::vector<double> smoothed = u;
    for(int k=0; k<3; k++) 
    { 
        #pragma omp parallel for
        for (int j = 1; j < nY - 1; j++) 
        {
            for (int i = 1; i < nX - 1; i++) 
            {
                int l = i + j * nX;
                smoothed[l] = (u[l] + u[l+1] + u[l-1] + u[l+nX] + u[l-nX]) / 5.0;
            }
        }
        u = smoothed;
    }
    u_old = u;
    

    double t=dt;
    int frame =1;
    while (t<tMax)
    {
        t+=dt;
        frame++;
        FIELD(u,u_old,t);
        if (frame%saveStep==0)
        {
            {
                std::lock_guard<std::mutex> lock(queueMutex);
                saveQueue.push({frame, u_old}); 
            }
            cv.notify_one();
            domainWall.push_back(domainWallsSurface(u_old));
        }
        tmp=u_old;
        u_old=u;
        u=tmp;
    }
    done = true;
    cv.notify_all();
    writer1.join();
    writer2.join();

    std::ofstream fileSurface("DomainSurface.dat");
    int index=2;
    for (const auto& vec:domainWall)
    {
        fileSurface<<dt*index*saveStep<<" "<<vec<<"\n";
        index++;
    }
    fileSurface.close();
    
    return 0;
}