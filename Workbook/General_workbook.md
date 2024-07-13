# Workbook

## 目录

* `git`使用原则与方式
* 代码框架
* 代码规范

## `git`使用原则与方式

### 1. 减少`master`分支修改

仅将经过测试的模块加入`master`分支，以避免新加入模组瘫痪现有程序。

可以各自建立开发使用的分支，参考以下过程：

#### 在远端建立分支并同步到本地

1. 在远端资源库进行建立新分支：点击页面中上方“+”，选择“New branch”，给新分支命名之后，即可确认建立新分支。

2. 将分支信息下载到本地：启动终端，使用`git-remote`确认远端资源库在本地的名称（以下以`origin`为例），随后使用`git-fetch`，并使用`git-branch`检查分支情况。（`git-fetch`相当于`git-pull`过程的子步骤，`git-pull`相当于fetch到本地之后自动合并更改。）
    完整命令如下：

    ```bash
    git fetch remote
    git branch --list
    ```

    如果新分支与本地的所有现存分支都不匹配，这一步之后显示的分支列表应当还没有更新。此时只需要手动切换到相应分支上（以`Eric-dev-Class-PMT`为例）：

    ```bash
    git checkout Eric-dev-Class-PMT
    ```

    输出结果大致如下：

    ```bash
    分支 'Eric-dev-Class-PMT' 设置为跟踪 'origin/Eric-dev-Class-PMT'。
    切换到一个新分支 'Eric-dev-Class-PMT'
    ```

    这相当于根据远端新分支自动建立本地分支，同时建立跟踪。这时再运行`git branch --list`，就可以看到完整分支情况：



## 代码框架

## 代码规范

* 尽量避免`for`循环：提高计算效率。
