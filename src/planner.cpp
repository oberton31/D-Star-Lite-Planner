/*=================================================================
 *
 * planner.cpp
 *
 *=================================================================*/
#include "../include/planner.h"
#include <math.h>
#include <queue>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <tuple>
#include <climits>
#include <string>
#include <iostream>
#include <functional>

//  hash for a 4-int tuple used for state keys
struct TupleHash4 {
    std::size_t operator()(const std::tuple<int,int,int,int> &s) const noexcept {
        std::size_t h = 1469598103934665603ULL;
        auto mix = [&](int v){ h ^= std::hash<int>()(v) + 0x9e3779b97f4a7c15ULL + (h<<6) + (h>>2); };
        mix(std::get<0>(s)); mix(std::get<1>(s)); mix(std::get<2>(s)); mix(std::get<3>(s));
        return h;
    }
};

// hash for a 3-int tuple (x,y,t) or similar
struct TupleHash3 {
    std::size_t operator()(const std::tuple<int,int,int> &s) const noexcept {
        std::size_t h = 1469598103934665603ULL;
        auto mix = [&](int v){ h ^= std::hash<int>()(v) + 0x9e3779b97f4a7c15ULL + (h<<6) + (h>>2); };
        mix(std::get<0>(s)); mix(std::get<1>(s)); mix(std::get<2>(s));
        return h;
    }
};

// hash for a 2-int tuple
struct TupleHash2 {
    std::size_t operator()(const std::tuple<int,int> &s) const noexcept {
        std::size_t h = 1469598103934665603ULL;
        auto mix = [&](int v){ h ^= std::hash<int>()(v) + 0x9e3779b97f4a7c15ULL + (h<<6) + (h>>2); };
        mix(std::get<0>(s)); mix(std::get<1>(s));
        return h;
    }
};

#define GETMAPINDEX(X, Y, XSIZE, YSIZE) ((Y - 1) * XSIZE + (X - 1))

#if !defined(MAX)
#define MAX(A, B) ((A) > (B) ? (A) : (B))
#endif

#if !defined(MIN)
#define MIN(A, B) ((A) < (B) ? (A) : (B))
#endif

#define NUMOFDIRS 9 // 8 connected + staying stationary

// Class for 3D mapping states
class Sparse3DMap {
private:
    std::unordered_map<std::tuple<int,int,int>, int, TupleHash3> data;
public:
    int get(int x, int y, int t) const {
        auto it = data.find({x, y, t});
        return it != data.end() ? it->second : INT_MAX;
    }

    void set(int x, int y, int t, int val) {
        data[{x, y, t}] = val;
    }
};

int start_epsilon_3d = 100;
int start_epsilon_2d = 100;

// global variables for 3d
std::unordered_set<std::tuple<int, int, int, int>, TupleHash4> incons;
std::unordered_set<std::tuple<int, int, int>, TupleHash3> open_set_unique_3d;
Sparse3DMap g_map;

// global variables for 2d
std::unordered_set<std::tuple<int, int>, TupleHash2> open_set_unique_2d;
std::unordered_set<std::tuple<int, int, int>, TupleHash3> incons_2d;
std::vector<std::vector<int>> g_map_2d;
std::vector<std::vector<int>> min_dist;
// Calculate heuristic based on 2D Djikstra search from robot
void calc_h(
    std::vector<std::vector<int>> &h_map, 
    int target_steps,
    int curr_time,
    const int *dX, 
    const int *dY, 
    int x_size, 
    int y_size, 
    int *map, 
    int robotposeX,
    int robotposeY,
    int collision_thresh)
{
    std::priority_queue<std::tuple<int, int, int>, std::vector<std::tuple<int, int, int>>, std::greater<std::tuple<int, int, int>>> pq;
    pq.push({0, robotposeX, robotposeY});

    while (!pq.empty())
    {
        auto current = pq.top();
        pq.pop();
        int dist = std::get<0>(current);
        int x = std::get<1>(current);
        int y = std::get<2>(current);

        if (dist + 1 < target_steps - curr_time)
        {
            for (int dir = 1; dir < NUMOFDIRS; dir++) // skip staying in place dir
            {
                int x_new = x + dX[dir];
                int y_new = y + dY[dir];
                if (x_new >= 1 && x_new <= x_size && y_new >= 1 && y_new <= y_size) // need this check on distance since not closed list
                {
                    int cost = (int)map[GETMAPINDEX(x_new, y_new, x_size, y_size)];
                    int dist_new = dist + 1;
                    if (cost < collision_thresh && h_map[x_new][y_new] > dist_new)
                    {
                        h_map[x_new][y_new] = dist_new;
                        pq.push({dist_new, x_new, y_new});
                    }
                }
            }
        }
    }
}

// 3D backwards search inspired by D* algorithm
std::tuple<bool, int, int> D_star(
    std::vector<std::vector<int>> &h_map, 
    int target_steps,
    int *target_traj,
    int curr_time, 
    const int *dX, 
    const int *dY,
    int x_size,
    int y_size,
    int robotposeX,
    int robotposeY,
    int *map, 
    int collision_thresh,
    int epsilon,
    int& steps_budget)
{
    std::priority_queue<std::tuple<int, int, int, int>, std::vector<std::tuple<int, int, int, int>>, std::greater<std::tuple<int, int, int, int>>> open_set;
    for (auto it = open_set_unique_3d.begin(); it != open_set_unique_3d.end(); )
    {
        int x = std::get<0>(*it);
        int y = std::get<1>(*it);
        int t = std::get<2>(*it);

        if (t < curr_time) {
            it = open_set_unique_3d.erase(it);  // erase invalid state
            continue;
        }

        int f_val = INT_MAX;
        if (h_map[x][y] != INT_MAX) {
            f_val = g_map.get(x, y, t) + epsilon * h_map[x][y];
        }
        open_set.push({f_val, x, y, t});
        ++it;
    }

    for (int t = curr_time; t < target_steps; t++)
    {
        int targetX = target_traj[t];
        int targetY = target_traj[t + target_steps];
        g_map.set(targetX, targetY, t, 0);
        open_set.push({h_map[targetX][targetY], targetX, targetY, t});
        open_set_unique_3d.insert({targetX, targetY, t});
    }

    std::unordered_set<std::tuple<int, int, int>, TupleHash3> closed_set;

    int f_goal = g_map.get(robotposeX, robotposeY, curr_time);
    bool success = false;

    while (!open_set.empty() && steps_budget > 0)
    {
        auto current = open_set.top();
        open_set.pop();
        int f = std::get<0>(current);
        int x = std::get<1>(current);
        int y = std::get<2>(current);
        int t = std::get<3>(current);
        closed_set.insert({x, y, t});
        open_set_unique_3d.erase({x, y, t});
        steps_budget--;
        if (f > f_goal)
        {
            success = true;
            break;
        }
        if (t < curr_time)
        {
            continue;
        }
        if (x == robotposeX && y == robotposeY && t == curr_time)
        {
            success = true;
            break;
        }
        for (int dir = 0; dir < NUMOFDIRS; dir++)
        {
            int x_new = x + dX[dir];
            int y_new = y + dY[dir];
            int t_new = t - 1;
            if (x_new >= 1 && x_new <= x_size && y_new >= 1 && y_new <= y_size && t_new >= curr_time)
            {
                int cost = (int)map[GETMAPINDEX(x_new, y_new, x_size, y_size)];
                if (cost < collision_thresh)
                {
                    int tentative_g_score = g_map.get(x, y, t) + cost;

                    if (tentative_g_score < g_map.get(x_new, y_new, t_new))
                    {
                        g_map.set(x_new, y_new, t_new, tentative_g_score);
                        int f_val = INT_MAX;
                        if (h_map[x_new][y_new] != INT_MAX)
                        {
                            f_val = tentative_g_score + epsilon * h_map[x_new][y_new];
                        }
                        if (!closed_set.count({x_new, y_new, t_new}))
                        {
                            open_set.push({f_val, x_new, y_new, t_new}); // will insert multiple copies, that is okay though since closed set will handle it
                            open_set_unique_3d.insert({x_new, y_new, t_new});
                        }
                        else
                        {
                            incons.insert({f_val, x_new, y_new, t_new});
                        }
                    }
                }
            }
        }
    }

    for (const auto &incon : incons)
    {
        int x = std::get<1>(incon);
        int y = std::get<2>(incon);
        int t = std::get<3>(incon);
        if (t > curr_time)
        {
            int f_val = INT_MAX;
            if (h_map[x][y] != INT_MAX)
            {
                f_val = g_map.get(x, y, t) + epsilon * h_map[x][y];
            }
            open_set_unique_3d.insert({x, y, t});
        }
    }
    incons.clear();

    if (success)
    {
        int x = robotposeX;
        int y = robotposeY;
        int t = curr_time;

        int min_g = INT_MAX;
        int x_step = 0;
        int y_step = 0;
        for (int dir = 0; dir < NUMOFDIRS; dir++)
        {
            int x_candidate = x + dX[dir];
            int y_candidate = y + dY[dir];
            int t_candidate = t + 1;
            if (x_candidate >= 1 && x_candidate <= x_size && y_candidate >= 1 && y_candidate <= y_size && t_candidate <= target_steps)
            {
                if (g_map.get(x_candidate, y_candidate, t_candidate) < min_g)
                {
                    min_g = g_map.get(x_candidate, y_candidate, t_candidate);
                    x_step = dX[dir];
                    y_step = dY[dir];
                }
            }
        }
        return {true, x_step, y_step};
    }
    else
    {
        return {false, 0, 0};
    }

}

// fallback 2D planner based on the D* lite algorithm
std::tuple<bool, int, int> D_star_2d(
    std::vector<std::vector<int>> &h_map_2d, 
    int target_steps,
    int goalX,
    int goalY,
    int curr_time,
    const int *dX, 
    const int *dY,
    int x_size,
    int y_size,
    int robotposeX,
    int robotposeY,
    int *map, 
    int collision_thresh,
    int &step_budget,
    int epsilon
)
{
    std::priority_queue<std::tuple<int, int, int>, std::vector<std::tuple<int, int, int>>, std::greater<std::tuple<int, int, int>>> open_set_2d;
    for (const auto& state : open_set_unique_2d)
    {
        int x = std::get<0>(state);
        int y = std::get<1>(state);
        int f_val = INT_MAX;
        if (h_map_2d[x][y] != INT_MAX)
        {
            f_val = g_map_2d[x][y] + epsilon * h_map_2d[x][y];
        }
        open_set_2d.push({f_val, x, y});
    }

    g_map_2d[goalX][goalY] = 0;
    open_set_2d.push({h_map_2d[goalX][goalY], goalX, goalY});
    open_set_unique_2d.insert({goalX, goalY});
    int f_goal = g_map_2d[robotposeX][robotposeY];
    bool success = false;
    std::unordered_set<std::tuple<int, int>, TupleHash2> closed_set;

    // std::vector<std::vector<int>> min_dist(x_size + 1, (std::vector<int>(y_size + 1, INT_MAX)));
    min_dist[goalX][goalY] = 0;

    while (!open_set_2d.empty() && step_budget > 0)
    {
        auto current = open_set_2d.top();
        open_set_2d.pop();
        int f = std::get<0>(current);
        int x = std::get<1>(current);
        int y = std::get<2>(current);

        int dist = min_dist[x][y];
        closed_set.insert({x, y});
        open_set_unique_2d.erase({x, y});
        if (f > f_goal)
        {
            success = true;
            break;
        }
        if (x == robotposeX && y == robotposeY && dist <= target_steps - curr_time)
        {
            success = true;
            break;
        }
        step_budget--;
        for (int dir = 0; dir < NUMOFDIRS; dir++)
        {
            int x_new = x + dX[dir];
            int y_new = y + dY[dir];
            int dist_new = dist + 1;
            if (x_new >= 1 && x_new <= x_size && y_new >= 1 && y_new <= y_size && dist_new <= target_steps - curr_time)
            {
                int cost = (int)map[GETMAPINDEX(x_new, y_new, x_size, y_size)];
                if (cost < collision_thresh)
                {
                    min_dist[x_new][y_new] = MIN(min_dist[x_new][y_new], dist_new);
                    int tentative_g_score = g_map_2d[x][y] + cost;

                    if (tentative_g_score < g_map_2d[x_new][y_new])
                    {
                        g_map_2d[x_new][y_new] = tentative_g_score;
                        int f_val = INT_MAX;
                        if (h_map_2d[x_new][y_new] != INT_MAX)
                        {
                            f_val = tentative_g_score + epsilon * h_map_2d[x_new][y_new];
                        }
                        if (!closed_set.count({x_new, y_new}))
                        {
                            open_set_unique_2d.insert({x, y});
                            open_set_2d.push({f_val, x_new, y_new});
                        }
                        else
                        {
                            incons_2d.insert({f_val, x_new, y_new});
                        }
                    }
                }
            }
        }
    }

    for (const auto &incon : incons_2d)
    {
        int x = std::get<1>(incon);
        int y = std::get<2>(incon);
        int f_val = INT_MAX;
        if (h_map_2d[x][y] != INT_MAX)
        {
            f_val = g_map_2d[x][y] + epsilon * h_map_2d[x][y];
        }
        open_set_unique_2d.insert({x, y});
    }
    incons_2d.clear();

    if (success)
    {
        int x = robotposeX;
        int y = robotposeY;

        int min_g = INT_MAX;
        int x_step = 0;
        int y_step = 0;
        for (int dir = 0; dir < NUMOFDIRS; dir++)
        {
            int x_candidate = x + dX[dir];
            int y_candidate = y + dY[dir];
            if (x_candidate >= 1 && x_candidate <= x_size && y_candidate >= 1 && y_candidate <= y_size)
            {
                if (g_map_2d[x_candidate][y_candidate] < min_g && min_dist[x_candidate][y_candidate] < target_steps - curr_time - 1)
                {
                    min_g = g_map_2d[x_candidate][y_candidate];
                    x_step = dX[dir];
                    y_step = dY[dir];
                }
            }
        }
        return {true, x_step, y_step};
    }
    else
    {
        return {false, 0, 0};
    }

}

void planner(
    int *map,
    int collision_thresh,
    int x_size,
    int y_size,
    int robotposeX,
    int robotposeY,
    int target_steps,
    int *target_traj,
    int targetposeX,
    int targetposeY,
    int curr_time,
    int *action_ptr)
{
    // hyperparams
    int max_search_steps_3d = 75000;
    int max_search_steps_2d = 1000000;

    int dX[NUMOFDIRS] = {0, -1, -1, -1, 0, 0, 1, 1, 1};
    int dY[NUMOFDIRS] = {0, -1, 0, 1, -1, 1, -1, 0, 1};

    std::vector<std::vector<int>> h_map(x_size + 1, std::vector<int>(y_size + 1, INT_MAX));

    calc_h(h_map, target_steps, curr_time, dX, dY, x_size, y_size, map, targetposeX, targetposeY, collision_thresh);

    int epsilon_3d = start_epsilon_3d;
    bool success = false;
    int x_step = 0;
    int y_step = 0;
    while (max_search_steps_3d > 0)
    {
        auto result = D_star(h_map, target_steps, target_traj, curr_time, dX, dY, x_size, y_size, robotposeX, robotposeY, map, collision_thresh, epsilon_3d, max_search_steps_3d);
        bool episode_success = std::get<0>(result);
        int x_step_new = std::get<1>(result);
        int y_step_new = std::get<2>(result);
        if (episode_success)
        {
            success = true;
            x_step = x_step_new;
            y_step = y_step_new;
            start_epsilon_3d = MIN(epsilon_3d, 50);
            if (epsilon_3d > 1)
            {
                epsilon_3d = epsilon_3d / 2;
            }
            else
            {
                break;
            }
        }
        else
        {
            break;
        }
    }

    if (!success)
    {    
        int epsilon_2d = start_epsilon_2d;

        while (max_search_steps_2d > 0) {
            if (g_map_2d.empty())
            {
                g_map_2d = std::vector<std::vector<int>>(x_size + 1, std::vector<int>(y_size + 1, INT_MAX));
            }
            if (min_dist.empty())
            {
                min_dist = std::vector<std::vector<int>>(x_size + 1, std::vector<int>(y_size + 1, INT_MAX));
            }
            std::vector<std::vector<int>> h_map_2d(x_size + 1, std::vector<int>(y_size + 1, INT_MAX));
            int goalX = target_traj[target_steps - 1];
            int goalY = target_traj[2 * target_steps - 1];
            auto result_2d = D_star_2d(h_map, target_steps, goalX, goalY, curr_time, dX, dY, x_size, y_size, robotposeX, robotposeY, map, collision_thresh, max_search_steps_2d, epsilon_2d);
            bool episode_success = std::get<0>(result_2d);
            int x_step_new = std::get<1>(result_2d);
            int y_step_new = std::get<2>(result_2d);
            if (episode_success)
            {
                success = true;
                x_step = x_step_new;
                y_step = y_step_new;
                start_epsilon_2d = MIN(epsilon_2d, 20);
                if (epsilon_2d > 1)
                {
                    epsilon_2d = epsilon_2d / 2;
                }
                else
                {
                    break;
                }
            }
            else
            {
                break;
            }
        }
    }

    action_ptr[0] = robotposeX + x_step;
    action_ptr[1] = robotposeY + y_step;
}